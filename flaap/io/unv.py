"""I-DEAS / SDRC Universal File (``.unv`` / ``.uff``) modal data: FE modes and measured (GVT) modes.

Datasets read (layout: SDRC "I-DEAS Master Series - Universal File Formats"; the dataset pages are mirrored by
the University of Cincinnati SDRL, https://www.ceas3.uc.edu/sdrluff/, and restated in the pyuff documentation,
https://pyuff.readthedocs.io):

======  ==========================================================================================
164     units: code, description, length / force / temperature factors (SI value = file value / factor)
15      nodes, single precision (label, definition CS, displacement CS, colour, x y z)
781     nodes, double precision (same two-record layout as 2411)
2411    nodes, double precision (label, export CS, displacement CS, colour / x y z in the part system)
18      coordinate systems by origin, +x point and +xz-plane point
2420    coordinate systems by a 4 x 3 matrix (3 x 3 orientation + origin)
780     elements (old), 2412 elements: display connectivity (shells, plane elements, beams, linear solids)
82      trace lines: display edges (test geometry)
55      data at nodes: analysis type 2 (normal mode: frequency, modal mass, damping) and 3 / 7 (complex
        eigenvalue: eigenvalue, modal A, modal B); data characteristic 2 / 3 (3-DOF / 6-DOF vector);
        specific data type 8 / 11 / 12 (displacement, velocity, acceleration); real or complex values
2414    analysis data, dataset location 1 (data at nodes): the same content as 55
======  ==========================================================================================
Every other dataset (151 header, 58 / 58b functions, 2400, 2429 groups, ...) is skipped; the binary part of a
58b dataset is skipped by its byte count.

Units
    Dataset 164 is honoured: lengths and translations are divided by the length factor, generalized masses are
    converted with the mass unit ``length factor / force factor`` [kg].  Explicit ``length_scale`` /
    ``mass_scale`` override it; with neither a 164 dataset nor scales the file is read as SI and
    ``info["units"]`` is None (the launcher warns).

Coordinate systems
    Node coordinates of 2411 / 781 are part (global) coordinates; those of dataset 15 are in the node's
    definition system.  Mode shape values are in the node's displacement system.  System 0, systems that are
    the identity and an undefined system 1 (the I-DEAS default part system; most exporters write ``1 1 11``
    without a coordinate-system dataset) are global.  Cartesian systems of dataset 18 are applied (the three defining points make the
    orientation unambiguous).  For dataset 2420 the documentation at hand does not say whether the rows or the
    columns of the 3 x 3 block are the local axes, so non-identity 2420 systems are only applied when the
    caller states it (``cs_matrix="rows"`` / ``"columns"``); otherwise the reader stops with an explanation.
    Cylindrical and spherical displacement systems are not transformed (error).

Measured modes
    Real normal modes are used as they are.  Complex modes (data type 5 / 6) are rotated to their best real
    phase and the imaginary rest is dropped (:func:`flaap.io.modal_import.real_mode`); the modal phase
    collinearity of every mode is reported and a low value is flagged.  The frequency of a complex mode is
    ``|eigenvalue| / 2 pi``; its modal mass is taken from modal A (``a = 2 i omega_d m`` for a proportionally
    damped mode) when that gives a positive real number.

Generalized mass: the modal mass of the file when it is positive, else the rule of
:func:`flaap.io.modal_import.resolve_gen_mass` (``modal_mass`` option, or unit mass with a warning).
"""
from __future__ import annotations

import math
import os
import re

import numpy as np
from ..errors import id_phrase as _id_phrase, number_list as _number_list

from ..structures.modal import ModalModel
from .modal_import import BadRowError, ImportFormatError, assemble, missing_rows, pick_modes, real_mode, resolve_gen_mass

__all__ = ["read_unv_modal", "write_unv", "probe_unv", "scan_unv", "UNV_UNIT_CODES"]

# FLAAP unit system -> (I-DEAS units code, description)
UNV_UNIT_CODES = {"si": (1, "SI: Meter (newton)"), "ft_slug_s": (2, "BG: Foot (pound f)"),
                  "mm_kg_s": (5, "MM: mm (milli newton)"), "in_lbf_s": (7, "IN: Inch (pound f)"),
                  "mm_tonne_s": (10, "MN: mm (newton)"), "cm_g_s": (9, "USER_DEFINED cm-g-s")}
_BEAMS = (11, 21, 22, 23, 24)
_HEXA = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+|[-+]\d+)?")
_MPC_LOW = 0.9


def _fl(tok: str) -> float:
    t = tok.strip().replace("D", "E").replace("d", "e")
    try:
        return float(t)
    except ValueError:
        m = re.fullmatch(r"([-+]?(?:\d+\.?\d*|\.\d+))([-+]\d+)", t)          # 1.234-105: exponent without E
        if m:
            return float(m.group(1) + "E" + m.group(2))
        raise


class _BadLine(BadRowError):
    """A damaged data line: must not be skipped like a line of another kind."""


def _reals(line: str, width: int = 13) -> list[float]:
    """Numbers of a fixed-column real record (fields may touch; D exponents)."""
    try:
        return [_fl(t) for t in line.split()]
    except ValueError:
        pass
    s = line.rstrip("\r\n")
    try:
        out = [_fl(s[i:i + width]) for i in range(0, len(s), width) if s[i:i + width].strip()]
        if out:
            return out
    except ValueError:
        pass
    left = _NUM.sub(" ", s).split()
    if left:                                  # dropping it would shift every value behind it
        raise _BadLine(f"the data line '{s.strip()[:80]}' has {left[0]!r} where a number belongs")
    return [_fl(t) for t in _NUM.findall(s)]


def _ints(line: str) -> list[int]:
    try:
        return [int(t) for t in line.split()]
    except ValueError:
        s = line.rstrip("\r\n")
        return [int(s[i:i + 10]) for i in range(0, len(s), 10) if s[i:i + 10].strip()]


def _datasets(path: str):
    """Yield ``(dataset number, lines)`` of a universal file; the binary block of 58b datasets is skipped."""
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
    if not raw.strip():
        raise ImportFormatError(f"{path}: empty file")
    txt = raw.decode("latin-1")
    n, pos = len(txt), 0
    found = False

    def line():
        nonlocal pos
        e = txt.find("\n", pos)
        e = n if e < 0 else e
        s = txt[pos:e]
        pos = e + 1
        return s.rstrip("\r")

    def delim(s):
        t = s.strip()
        return t == "-1" and len(s) - len(s.lstrip()) <= 6

    while pos < n:
        s = line()
        if not delim(s):
            continue
        if pos >= n:
            break
        head = line()
        if delim(head):                       # closing delimiter of a block we did not open: resynchronise
            pos -= len(head) + 1
            continue
        tok = head.split()
        if not tok:
            continue
        if tok[0].lower().endswith("b") and tok[0][:-1].isdigit():           # 58b: ASCII lines, then binary
            try:
                nasc, nbyte = int(tok[3]), int(tok[4])
            except (IndexError, ValueError):
                nasc, nbyte = 11, 0
            for _ in range(nasc):
                line()
            pos += nbyte
            while pos < n and not delim(line()):
                pass
            found = True
            continue
        try:
            num = int(tok[0])
        except ValueError:
            continue
        body = []
        while pos < n:
            s = line()
            if delim(s):
                break
            body.append(s)
        found = True
        yield num, body
    if not found:
        raise ImportFormatError(f"{path}: it has no universal-file datasets, which are blocks between lines holding only -1"
                                + (", and it is a binary file" if "\x00" in txt[:4096] else ""))


class _Scan:
    def __init__(self):
        self.nodes: dict[int, tuple[np.ndarray, int, int]] = {}      # id -> (xyz, definition CS, displacement CS)
        self.node_local: set[int] = set()                            # nodes whose xyz is in the definition CS (15)
        self.cs: dict[int, dict] = {}                                # id -> {type, A (3x3 as printed) | R, origin, src}
        self.elements = {"quads": [], "tris": [], "edges": []}
        self.units = None                                            # {code, description, length, force}
        self.modes: list[dict] = []
        self.counts: dict[int, int] = {}
        self.skipped: list[str] = []


def _nodes15(body, sc: _Scan):
    for s in body:
        t = s.split()
        if len(t) < 7:
            if len(s) >= 79:
                t = [s[0:10], s[10:20], s[20:30], s[30:40], s[40:53], s[53:66], s[66:79]]
            else:
                continue
        try:
            nid = int(t[0])
            sc.nodes[nid] = (np.array([_fl(x) for x in t[4:7]]), int(t[1]), int(t[2]))
            sc.node_local.add(nid)
        except ValueError:
            raise _BadLine(f"the node line '{s.strip()[:80]}' (dataset 15) has text where a number belongs") from None


def _nodes2411(body, sc: _Scan):
    for i in range(0, len(body) - 1, 2):
        try:
            t = _ints(body[i])
            xyz = _reals(body[i + 1], 25)
            sc.nodes[t[0]] = (np.array(xyz[:3], float), t[1] if len(t) > 1 else 0, t[2] if len(t) > 2 else 0)
            sc.node_local.discard(t[0])
        except _BadLine as exc:
            raise _BadLine(f"node {t[0]} (dataset 2411): {exc}") from None
        except (ValueError, IndexError):
            raise _BadLine(f"the node line '{body[i].strip()[:60]}' (dataset 2411) cannot be read") from None


def _face(desc: int, g: list[int], sc: _Scan):
    n = len(g)
    if desc in _BEAMS or n == 2:
        sc.elements["edges"] += [(g[k], g[k + 1]) for k in range(n - 1)]
    elif desc >= 100:                                    # solids: linear tetra / wedge / brick faces
        if n == 4:
            sc.elements["tris"] += [(g[0], g[1], g[2]), (g[0], g[1], g[3]), (g[1], g[2], g[3]), (g[2], g[0], g[3])]
        elif n == 6:
            sc.elements["tris"] += [(g[0], g[1], g[2]), (g[3], g[4], g[5])]
            sc.elements["quads"] += [(g[0], g[1], g[4], g[3]), (g[1], g[2], g[5], g[4]), (g[2], g[0], g[3], g[5])]
        elif n == 8:
            sc.elements["quads"] += [tuple(g[k] for k in f) for f in _HEXA]
    elif n == 3:
        sc.elements["tris"].append(tuple(g))
    elif n == 4:
        sc.elements["quads"].append(tuple(g))
    elif n == 6:                                         # parabolic triangle: corners are nodes 1, 3, 5
        sc.elements["tris"].append((g[0], g[2], g[4]))
    elif n == 8:                                         # parabolic quadrilateral: corners 1, 3, 5, 7
        sc.elements["quads"].append((g[0], g[2], g[4], g[6]))


def _elements(body, sc: _Scan, old: bool):
    i = 0
    try:
        while i < len(body):
            h = _ints(body[i])
            i += 1
            desc, nn = h[1], h[-1]
            if desc in _BEAMS:
                i += 1                                   # beam orientation / end releases record
            g: list[int] = []
            while len(g) < nn and i < len(body):
                g += _ints(body[i])
                i += 1
            if len(g) == nn and (len(h) == (8 if old else 6)):
                _face(desc, g, sc)
    except (ValueError, IndexError):
        sc.skipped.append("element dataset partly unreadable (display connectivity only)")


def _trace(body, sc: _Scan):
    try:
        g: list[int] = []
        for s in body[2:]:
            g += _ints(s)
        for a, b in zip(g[:-1], g[1:]):
            if a > 0 and b > 0:
                sc.elements["edges"].append((a, b))
    except ValueError:
        pass


def _cs18(body, sc: _Scan):
    for i in range(0, len(body) - 3, 4):
        try:
            h = _ints(body[i])
            p = _reals(body[i + 2]) + _reals(body[i + 3])
            o, px, pz = np.array(p[0:3]), np.array(p[3:6]), np.array(p[6:9])
            ex = px - o
            ey = np.cross(pz - o, ex)
            if np.linalg.norm(ex) == 0 or np.linalg.norm(ey) == 0:
                R = None
            else:
                ex /= np.linalg.norm(ex)
                ey /= np.linalg.norm(ey)
                R = np.column_stack([ex, ey, np.cross(ex, ey)])          # columns: local axes in the reference
            sc.cs[h[0]] = {"type": h[1], "ref": h[2] if len(h) > 2 else 0, "R": R, "origin": o, "src": 18,
                           "name": body[i + 1].strip()}
        except _BadLine as exc:
            raise _BadLine(f"coordinate system {h[0]} (dataset 18): {exc}") from None
        except (ValueError, IndexError):
            raise _BadLine(f"the coordinate system line '{body[i].strip()[:60]}' (dataset 18) cannot be read") from None


def _cs2420(body, sc: _Scan):
    i = 2
    while i + 5 < len(body):
        try:
            h = _ints(body[i])
            A = np.array([_reals(body[i + 2 + k], 25)[:3] for k in range(4)], float)
            sc.cs[h[0]] = {"type": h[1], "ref": 0, "A": A[:3], "origin": A[3], "src": 2420, "name": body[i + 1].strip()}
        except _BadLine as exc:
            raise _BadLine(f"coordinate system {h[0]} (dataset 2420): {exc}") from None
        except (ValueError, IndexError):
            raise _BadLine(f"the coordinate system line '{body[i].strip()[:60]}' (dataset 2420) cannot be read") from None
        i += 6


def _units(body, sc: _Scan):
    try:
        code = int(body[0][:10])
        desc = body[0][10:30].strip()
        f = _reals(body[1], 25)
        sc.units = {"code": code, "description": desc, "length": float(f[0]), "force": float(f[1])}
    except (ValueError, IndexError):
        sc.units = {"code": None, "description": "unreadable dataset 164", "length": float("nan"), "force": float("nan")}


def _nodal_data(body, i0: int, ndv: int, cplx: bool) -> dict:
    nval = ndv * (2 if cplx else 1)
    data = {}
    i = i0
    while i < len(body):
        t = body[i].split()
        if not t:
            i += 1
            continue
        if len(t) != 1:                       # a value more or less in the lines before
            raise _BadLine(f"the shape data have the line '{body[i].strip()[:80]}' where a node number belongs"
                           + (f" (after node {next(reversed(data))}: {nval} values per node)" if data else ""))
        try:
            nid = int(t[0])
        except ValueError:
            raise _BadLine(f"the shape data have {t[0]!r} where a node number belongs") from None
        i += 1
        v: list[float] = []
        try:                                  # 6E13.5 (single) or 4-per-line double records: read until complete
            while len(v) < nval and i < len(body):
                v += _reals(body[i])
                i += 1
        except _BadLine as exc:
            raise _BadLine(f"shape data of node {nid}: {exc}") from None
        except ValueError:
            break
        if len(v) < nval:
            raise _BadLine(f"the shape data of node {nid} end after {len(v)} of {nval} values")
        a = np.asarray(v[:nval], float)
        data[nid] = a[0::2] + 1j * a[1::2] if cplx else a
    return data


def _mode_from(sc: _Scan, kind: int, atype: int, char: int, rtype: int, dtype_complex: bool, ndv: int, number,
               freq, mass, zeta, eig, modal_a, body, i0, title):
    if atype not in (2, 3, 7):
        sc.skipped.append(f"dataset {kind} '{title}': analysis type {atype} (not a normal mode / complex eigenvalue)")
        return
    if char not in (2, 3) or ndv not in (3, 6):
        sc.skipped.append(f"dataset {kind} '{title}': data characteristic {char} with {ndv} values per node "
                          "(not a 3-DOF / 6-DOF vector)")
        return
    if rtype not in (8, 11, 12, 0):
        sc.skipped.append(f"dataset {kind} '{title}': specific data type {rtype} (not displacement / velocity / "
                          "acceleration)")
        return
    data = _nodal_data(body, i0, ndv, dtype_complex)
    if not data:
        sc.skipped.append(f"dataset {kind} '{title}': no nodal values")
        return
    lam = complex(*eig) if eig is not None else 0j
    if atype in (3, 7) and abs(lam) > 0:
        f = abs(lam) / (2 * math.pi)
        z = -lam.real / abs(lam)
    else:
        f = float(freq or 0.0)
        z = float(zeta or 0.0)
    mass_c = 0j
    if isinstance(mass, (tuple, list)):                   # analysis type 7: complex modal mass
        mass_c, mass = complex(*mass), 0.0
    sc.modes.append({"number": number, "freq": f, "mass": float(mass or 0.0), "zeta": z, "lam": lam, "mass_c": mass_c,
                     "modal_a": complex(*modal_a) if modal_a is not None else 0j, "complex": dtype_complex,
                     "atype": atype, "rtype": rtype, "ndv": ndv, "data": data, "dataset": kind, "title": title})


def _ds55(body, sc: _Scan):
    try:
        title = body[0].strip()
        r6 = _ints(body[5])
        model, atype, char, rtype, dtype, ndv = r6[:6]
        r7 = _ints(body[6])
        nint, nreal = r7[0], r7[1]
        ints = r7[2:]
        i = 7
        while len(ints) < nint:
            ints += _ints(body[i])
            i += 1
        reals: list[float] = []
        while len(reals) < nreal:
            reals += _reals(body[i])
            i += 1
    except (ValueError, IndexError):
        sc.skipped.append("dataset 55 with an unreadable header")
        return
    reals += [0.0] * 6
    number = ints[1] if len(ints) > 1 else None
    if atype == 2:
        _mode_from(sc, 55, atype, char, rtype, dtype in (5, 6), ndv, number, reals[0], reals[1], reals[2], None, None,
                   body, i, title)
    else:
        _mode_from(sc, 55, atype, char, rtype, dtype in (5, 6), ndv, number, None,
                   0.0 if atype == 3 else tuple(reals[2:4]), 0.0, reals[0:2],
                   reals[2:4] if atype == 3 else None, body, i, title)


def _ds2414(body, sc: _Scan):
    try:
        title = body[1].strip()
        loc = int(body[2].split()[0])
        model, atype, char, rtype, dtype, ndv = _ints(body[8])[:6]
        r10 = _ints(body[9])
        r12 = _reals(body[11]) + [0.0] * 6
        r13 = _reals(body[12]) + [0.0] * 6
    except (ValueError, IndexError):
        sc.skipped.append("dataset 2414 with an unreadable header")
        return
    if loc != 1:
        sc.skipped.append(f"dataset 2414 '{title}': dataset location {loc} (only 1 = data at nodes is read)")
        return
    number = r10[5] if len(r10) > 5 else None
    freq = r12[1]
    if atype == 2 and not freq > 0 and r12[2] > 0:
        freq = math.sqrt(r12[2]) / (2 * math.pi)                       # eigenvalue (rad/s)^2 when no frequency
    _mode_from(sc, 2414, atype, char, rtype, dtype in (5, 6), ndv, number, freq, r12[3], r12[4], r13[0:2], r13[2:4],
               body, 13, title)


def scan_unv(path: str) -> _Scan:
    """Parse the datasets FLAAP uses (nodes, coordinate systems, units, elements, modal data at nodes)."""
    sc = _Scan()
    for num, body in _datasets(path):
        sc.counts[num] = sc.counts.get(num, 0) + 1
        if num == 164:
            _units(body, sc)
        elif num == 15:
            _nodes15(body, sc)
        elif num in (2411, 781):
            _nodes2411(body, sc)
        elif num == 2412:
            _elements(body, sc, old=False)
        elif num == 780:
            _elements(body, sc, old=True)
        elif num == 82:
            _trace(body, sc)
        elif num == 18:
            _cs18(body, sc)
        elif num == 2420:
            _cs2420(body, sc)
        elif num == 55:
            _ds55(body, sc)
        elif num == 2414:
            _ds2414(body, sc)
    return sc


def _unit_scales(sc: _Scan):
    """(length_scale, mass_scale, text) from dataset 164, or None when the file has none."""
    u = sc.units
    if u is None:
        return None
    lf, ff = u["length"], u["force"]
    if not (lf > 0 and ff > 0):
        raise ImportFormatError(f"dataset 164 (units) has no usable length / force factors ({lf}, {ff}): the unit "
                                "system of the file is unknown; give units (or length_scale / mass_scale)")
    return 1.0 / lf, lf / ff, f"code {u['code']} {u['description'] or ''}".strip()


def _is_identity(c: dict) -> bool:
    M = c.get("A") if c.get("src") == 2420 else c.get("R")
    return M is not None and c["type"] == 0 and np.allclose(M, np.eye(3), atol=1e-9)


def _cs_problems(sc: _Scan, used_nodes, cs_matrix) -> tuple[dict, list[str]]:
    """Rotation (columns = local axes in global) per displacement CS used by ``used_nodes``, and problems."""
    rot: dict[int, np.ndarray] = {}
    problems: list[str] = []
    used: dict[int, int] = {}
    for g in used_nodes:
        c = sc.nodes[g][2]
        if c:
            used[c] = used.get(c, 0) + 1
    for cid, n in sorted(used.items()):
        c = sc.cs.get(cid)
        if c is None and cid == 1:            # I-DEAS default: system 1 is the global Cartesian part system
            continue
        if c is None:
            problems.append(f"displacement coordinate system {cid} ({n} nodes) is not defined in the file "
                            "(dataset 18 / 2420)")
            continue
        if _is_identity(c):
            continue
        if c["type"] != 0:
            problems.append(f"displacement coordinate system {cid} ({n} nodes) is "
                            f"{'cylindrical' if c['type'] == 1 else 'spherical'}: not transformed by FLAAP")
            continue
        if c["src"] == 18:
            if c["R"] is None or c.get("ref", 0) not in (0, cid) and not _is_identity(sc.cs.get(c["ref"], {"type": 9})):
                problems.append(f"coordinate system {cid} (dataset 18) is degenerate or refers to the non-global "
                                f"system {c.get('ref')}")
                continue
            rot[cid] = c["R"]
        elif cs_matrix in ("rows", "columns"):
            rot[cid] = c["A"].T if cs_matrix == "rows" else c["A"]
        else:
            problems.append(f"displacement coordinate system {cid} ({n} nodes) is a rotated dataset-2420 system; "
                            "its matrix convention is not fixed by the documentation FLAAP was written from")
    return rot, problems


_CS_HINT = ("Export the mode shapes in the global (part / absolute) coordinate system, or - for rotated Cartesian "
            "dataset-2420 systems - state the matrix convention: unv_cs_matrix rows (rows of the 3 x 3 block are the "
            "local x, y, z axes in global coordinates) or unv_cs_matrix columns (the transpose), and check one mode "
            "shape plot.")


def _select(sc: _Scan, say) -> list[dict]:
    """One dataset per mode: displacement before velocity / acceleration, duplicates dropped, by mode number."""
    modes = sc.modes
    if not modes:
        return []
    seen: dict = {}
    out = []
    nums = [m["number"] for m in modes]
    numbered = all(n is not None and n > 0 for n in nums)
    dup = 0
    for k, m in enumerate(modes):
        key = m["number"] if numbered else k
        if key in seen:
            j = seen[key]
            if out[j]["rtype"] != 8 and m["rtype"] == 8:
                out[j] = m
            else:
                dup += 1
            continue
        seen[key] = len(out)
        out.append(m)
    if dup:
        say(f"  unv: {dup} further dataset(s) with a mode number already read are ignored (other load case / "
            "reference / response type)")
    if numbered:
        out.sort(key=lambda m: m["number"])
    return out


def _to_real(m: dict):
    """(data dict of real 6-vectors (padded), mpc, modal mass or 0)."""
    ids = list(m["data"])
    Z = np.array([m["data"][g] for g in ids])
    mass, mpc = m["mass"], 1.0
    if m["complex"]:
        X, mpc, theta = real_mode(Z[:, :3] if Z.shape[1] >= 3 else Z)            # phase from the translations
        X = (Z * np.exp(-1j * theta)).real
        a = m["modal_a"] * np.exp(-2j * theta)
        wd = abs(m["lam"].imag)
        if not mass > 0 and abs(a) > 0 and wd > 0:
            mc = a / (2j * wd)
            if mc.real > 0 and abs(mc.imag) <= 0.2 * mc.real:
                mass = float(mc.real)
            elif mc.real < 0 and abs(mc.imag) <= 0.2 * -mc.real:
                mass = float(-mc.real)
        if not mass > 0 and abs(m.get("mass_c", 0j)) > 0:
            mc = m["mass_c"] * np.exp(-2j * theta)
            if mc.real > 0 and abs(mc.imag) <= 0.2 * mc.real:
                mass = float(mc.real)
    else:
        X = Z.real
    out = np.zeros((len(ids), 6))
    out[:, :X.shape[1]] = X
    return dict(zip(ids, out)), mpc, mass


def probe_unv(path: str, cs_matrix=None) -> dict:
    """Cheap inventory for the preflight (no ModalModel is built)."""
    sc = scan_unv(path)
    modes = _select(sc, lambda s: None)
    used = sorted({g for m in modes for g in m["data"] if g in sc.nodes})
    _, problems = _cs_problems(sc, used, cs_matrix)
    local_def = sorted({sc.nodes[g][1] for g in used if g in sc.node_local and sc.nodes[g][1]})
    try:
        us = _unit_scales(sc)
        uerr = None
    except ImportFormatError as exc:
        us, uerr = None, str(exc)
    masses = [(_to_real(m)[2] if m["complex"] else m["mass"]) for m in modes]
    return {"datasets": dict(sc.counts), "nnodes": len(sc.nodes), "nmodes": len(modes),
            "freq_hz": [m["freq"] for m in modes], "units": None if us is None else us[2], "units_error": uerr,
            "unit_scales": None if us is None else us[:2], "cs_problems": problems, "local_definition_cs": local_def,
            "gen_mass_missing": int(sum(1 for x in masses if not x > 0)),
            "complex": int(sum(1 for m in modes if m["complex"])), "skipped": list(sc.skipped),
            "nodes_with_data": len(used)}


def read_unv_modal(path: str, nmodes: int | None = None, *, length_scale: float | None = None,
                   mass_scale: float | None = None, transform=None, origin=(0.0, 0.0, 0.0), modal_mass=None,
                   rigid: bool = False, skip_below_hz: float = 1e-3, cs_matrix: str | None = None,
                   log=None) -> ModalModel:
    """Modal model from a universal file (see the module docstring for datasets, units and coordinate systems).

    ``nmodes`` counts the elastic modes (default all); ``rigid=True`` keeps modes below ``skip_below_hz`` in
    front as zero-frequency modes.  ``length_scale`` / ``mass_scale`` (to SI) override dataset 164.
    ``cs_matrix``: ``"rows"`` / ``"columns"`` to apply rotated dataset-2420 displacement systems.
    The returned model has ``info`` = ``{"units", "mpc", "complex", "datasets"}``.
    """
    say = log if log is not None else (lambda s: None)
    sc = scan_unv(path)
    base = os.path.basename(path)
    if not sc.nodes:
        raise ImportFormatError(f"{path}: no node dataset (2411, 781 or 15); datasets in the file: "
                                f"{_number_list(sorted(sc.counts)) or 'none'}")
    modes = _select(sc, say)
    if not modes:
        why = ("; ".join(sc.skipped[:4]) + (" ..." if len(sc.skipped) > 4 else "")) if sc.skipped else \
            "no dataset 55 or 2414 (data at nodes)"
        raise ImportFormatError(f"{path}: no mode shapes found ({why}). FLAAP reads dataset 55 / 2414 with analysis "
                                "type 2 (normal mode) or 3 / 7 (complex eigenvalue), 3- or 6-DOF displacement data "
                                f"at nodes; datasets in the file: {_number_list(sorted(sc.counts)) or 'none'}")
    for t in sc.skipped[:6]:
        say(f"  unv: skipped {t}")
    f = np.array([m["freq"] for m in modes], float)
    if not np.isfinite(f).all():
        raise ImportFormatError(f"{path}: non-finite modal frequencies")
    keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, "unv")
    nrig = sum(1 for i in keep if abs(f[i]) < skip_below_hz)
    modes = [modes[i] for i in keep]
    reals = [_to_real(m) for m in modes]
    want = sorted(set().union(*(d.keys() for d, _, _ in reals)))
    ids = [g for g in want if g in sc.nodes]
    if not ids:
        raise ImportFormatError(f"{path}: none of the {len(want)} nodes with mode shape data has coordinates in the "
                                f"node dataset ({len(sc.nodes)} nodes)")
    if len(ids) < len(want):
        say(f"  unv: {len(want) - len(ids)} of {len(want)} nodes with mode shape data have no coordinates and are dropped")
    rot, problems = _cs_problems(sc, ids, cs_matrix)
    if problems:
        raise ImportFormatError(f"{path}: " + "; ".join(problems[:4]) + (" ..." if len(problems) > 4 else "")
                                + ". " + _CS_HINT)
    xyz = np.array([sc.nodes[g][0] for g in ids], float)
    for r, g in enumerate(ids):                       # dataset-15 coordinates are in the definition system
        dcs = sc.nodes[g][1]
        if g in sc.node_local and dcs:
            c = sc.cs.get(dcs)
            if (c is None and dcs == 1) or (c is not None and _is_identity(c)):
                continue
            if c is None:
                raise ImportFormatError(f"{path}: node {g} is defined in coordinate system {dcs}, which is not in "
                                        "the file (dataset 18 / 2420). " + _CS_HINT)
            if c["type"] != 0 or c["src"] != 18 or c["R"] is None:
                raise ImportFormatError(f"{path}: node {g} is defined in coordinate system {dcs}, which FLAAP does "
                                        "not transform (only Cartesian dataset-18 systems). " + _CS_HINT)
            xyz[r] = c["origin"] + c["R"] @ xyz[r]
    nm = len(modes)
    sh = np.zeros((len(ids), 6, nm))
    nmiss = 0
    for c, (d, _, _) in enumerate(reals):
        for r, g in enumerate(ids):
            v = d.get(g)
            if v is None:
                nmiss += 1
                continue
            R = rot.get(sc.nodes[g][2])
            sh[r, :, c] = v if R is None else np.concatenate([R @ v[:3], R @ v[3:]])
    if nmiss:
        say("  unv: WARNING " + missing_rows({c + 1: set(d) & set(ids) for c, (d, _, _) in enumerate(reals)},
                                               "shape values of node"))
    if rot:
        say(f"  unv: displacement coordinate systems {_number_list(sorted(rot))} rotated to global"
            + (f" (dataset 2420 matrices read as {cs_matrix})" if any(sc.cs[c]['src'] == 2420 for c in rot) else ""))
    mpcs = [m for _, m, _ in reals]
    ncomplex = sum(1 for m in modes if m["complex"])
    if ncomplex:
        say(f"  unv: {ncomplex} complex mode(s) reduced to real modes (best real phase); modal phase collinearity "
            f"min {min(mpcs):.3f}: " + ", ".join(f"{x:.3f}" for x in mpcs[:12]) + (" ..." if nm > 12 else ""))
        low = [modes[i]["number"] or i + 1 for i, x in enumerate(mpcs) if x < _MPC_LOW]
        if low:
            say(f"  unv: WARNING modes {low} have a modal phase collinearity below {_MPC_LOW}: they are not close "
                "to real normal modes (non-proportional damping, noise or two close modes); the real shapes used "
                "for flutter are an approximation")
    other = sorted({m["rtype"] for m in modes if m["rtype"] != 8})
    if other:
        say(f"  unv: mode shapes of specific data type {other} (0 unknown, 11 velocity, 12 acceleration) are used as "
            "displacement shapes (same shape, other scale: check the generalized masses)")
    gm = resolve_gen_mass([x if x > 0 else np.nan for _, _, x in reals], modal_mass, nm, say, "unv",
                          modes=[m["number"] or keep[i] + 1 for i, m in enumerate(modes)])
    us = _unit_scales(sc)
    if length_scale is None and mass_scale is None:
        if us is None:
            ls, ms, utext = 1.0, 1.0, None
            say("  unv: no dataset 164 (units): the file is read as SI (m, kg, s)")
        else:
            ls, ms, utext = us
            say(f"  unv: units from dataset 164: {utext} (length x {ls:.6g} m, mass x {ms:.6g} kg)")
    else:
        ls, ms = float(length_scale or 1.0), float(mass_scale or 1.0)
        utext = None if us is None else us[2]
        if us is not None and not (np.isclose(us[0], ls, rtol=1e-4) and np.isclose(us[1], ms, rtol=1e-4)):
            say(f"  unv: WARNING the config units (length x {ls:g}, mass x {ms:g}) override dataset 164 of the "
                f"file ({us[2]}: length x {us[0]:.6g}, mass x {us[1]:.6g})")
    labels = [f"{'rigid' if abs(m['freq']) < skip_below_hz else 'mode'}{m['number'] or keep[i] + 1}"
              for i, m in enumerate(modes)]
    mm = assemble(ids, xyz, sh, [m["freq"] for m in modes], gm, length_scale=ls, mass_scale=ms, transform=transform,
                  origin=origin, labels=labels, name="unv", elements=sc.elements, rigid_count=nrig)
    mm.info = {"units": utext, "mpc": mpcs, "complex": ncomplex, "datasets": dict(sc.counts),
               "zeta": [m["zeta"] for m in modes]}
    say(f"  unv: {base}: {len(ids)} nodes, {nm} modes ({'dataset ' + '/'.join(str(x) for x in sorted({m['dataset'] for m in modes}))}"
        f", {modes[0]['ndv']} DOF per node)")
    return mm


# ----------------------------------------------------------------------------------------------- writer
def _e13(v) -> str:
    return "".join(f"{float(x):13.5E}" for x in v)


def _d25(v) -> str:
    return "".join(f"{float(x):25.16E}".replace("E", "D") for x in v)


def write_unv(modal: ModalModel, path: str, elements: dict | None = None, *, units: str = "si", dataset: int = 55,
              ndof: int = 6, node_ids=None, phases=None, zeta=None, write_units: bool = True,
              old_nodes: bool = False, digits: int | None = None) -> str:
    """Write ``modal`` (SI) as a universal file: 164 units, 2411 nodes (15 with ``old_nodes``), 2412 elements and
    one dataset ``55`` or ``2414`` per mode (frequency, modal mass, 3- or 6-DOF shapes).

    ``units``: FLAAP unit-system name of the file (the SI data is converted to it).  ``phases`` (rad per mode)
    writes complex modes (analysis type 3) ``phi * exp(i phase)`` with eigenvalue ``-zeta w + i w sqrt(1-zeta^2)``
    and modal A ``2 i w_d m exp(2 i phase)`` - the form a GVT system exports.  The standard ``6E13.5`` data
    records hold 6 significant digits; ``digits`` > 6 writes wider free-format numbers (read back by FLAAP and
    most readers, not by strict fixed-column ones).
    """
    from .modal_import import unit_scales
    ls, ms = unit_scales(units)
    lf, ff = 1.0 / ls, 1.0 / (ls * ms)
    nodes = np.asarray(modal.nodes, float) / ls
    sh = np.asarray(modal.shapes, float).copy()
    sh[:, :3] /= ls
    gm = np.asarray(modal.gen_mass, float) / (ms * ls ** 2)
    f = np.asarray(modal.omega, float) / (2 * np.pi)
    nn, _, nm = sh.shape
    ids = np.asarray(node_ids if node_ids is not None else
                     (modal.node_ids if modal.node_ids is not None else np.arange(1, nn + 1)), int)
    zeta = np.zeros(nm) if zeta is None else np.broadcast_to(np.asarray(zeta, float), (nm,))
    code, desc = UNV_UNIT_CODES.get(str(units).lower(), (9, "USER_DEFINED"))

    def rec(v):
        if digits is None or digits <= 6:
            return [_e13(v[k:k + 6]) for k in range(0, len(v), 6)]
        w = digits + 8
        return ["".join(f"{float(x):{w}.{digits - 1}E}" for x in v[k:k + 6]) for k in range(0, len(v), 6)]

    L: list[str] = []
    if write_units:
        L += ["    -1", "   164", f"{code:10d}{desc:<20.20s}{2:10d}", _d25([lf, ff, 1.0]), _d25([273.15]), "    -1"]
    if old_nodes:
        L += ["    -1", "    15"] + [f"{int(g):10d}{0:10d}{0:10d}{8:10d}" + _e13(x) for g, x in zip(ids, nodes)] + ["    -1"]
    else:
        L += ["    -1", "  2411"]
        for g, x in zip(ids, nodes):
            L += [f"{int(g):10d}{1:10d}{1:10d}{11:10d}", _d25(x)]
        L.append("    -1")
    el = elements if elements is not None else getattr(modal, "elements", None) or {}
    rows = []
    for kind, desc_id in (("quads", 94), ("tris", 91), ("edges", 21)):
        for e in el.get(kind, []):
            rows.append((desc_id, [int(ids[int(i)]) for i in e]))
    if rows:
        L += ["    -1", "  2412"]
        for k, (d, g) in enumerate(rows, 1):
            L.append(f"{k:10d}{d:10d}{1:10d}{1:10d}{7:10d}{len(g):10d}")
            if d in _BEAMS:
                L.append(f"{0:10d}{1:10d}{1:10d}")
            L.append("".join(f"{x:10d}" for x in g))
        L.append("    -1")
    ndv = 6 if ndof == 6 else 3
    for m in range(nm):
        cplx = phases is not None
        ph = float(np.atleast_1d(phases)[m % len(np.atleast_1d(phases))]) if cplx else 0.0
        w = 2 * np.pi * f[m]
        lam = complex(-zeta[m] * w, w * math.sqrt(max(0.0, 1 - zeta[m] ** 2)))
        ma = 2j * lam.imag * gm[m] * np.exp(2j * ph)
        ident = [f"Mode {m + 1}: {(modal.labels or [''] * nm)[m]}"[:80], "written by flaap.io.unv.write_unv", "NONE",
                 "NONE", "NONE"]
        if dataset == 55:
            L += ["    -1", "    55"] + ident
            L.append(f"{1:10d}{3 if cplx else 2:10d}{3 if ndv == 6 else 2:10d}{8:10d}{5 if cplx else 2:10d}{ndv:10d}")
            if cplx:
                L += [f"{2:10d}{6:10d}{1:10d}{m + 1:10d}", _e13([lam.real, lam.imag, ma.real, ma.imag, 0.0, 0.0])]
            else:
                L += [f"{2:10d}{4:10d}{1:10d}{m + 1:10d}"] + rec([f[m], gm[m], zeta[m], 0.0])
        else:
            L += ["    -1", "  2414", f"{m + 1:10d}", ident[0], f"{1:10d}"] + ident
            L.append(f"{1:10d}{3 if cplx else 2:10d}{3 if ndv == 6 else 2:10d}{8:10d}{5 if cplx else 2:10d}{ndv:10d}")
            L.append(f"{1:10d}{0:10d}{1:10d}{0:10d}{1:10d}{m + 1:10d}{0:10d}{0:10d}")
            L.append(f"{0:10d}{0:10d}")
            L += rec([0.0, f[m], w * w, gm[m], zeta[m], 0.0])[:1]
            L.append(_e13([lam.real, lam.imag, ma.real, ma.imag, 0.0, 0.0] if cplx else [0.0] * 6))
        for r, g in enumerate(ids):
            v = sh[r, :ndv, m]
            if cplx:
                z = v * np.exp(1j * ph)
                v = np.column_stack([z.real, z.imag]).ravel()
            L.append(f"{int(g):10d}")
            L += rec(v)
        L.append("    -1")
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return str(path)


def write_unv_fields(path, title: str, points, steps: list, *, quads=(), tris=(), lines=(), node_ids=None, prop=None,
                     time_name: str = "step") -> str:
    """Write a mesh and its results as a universal file (SI): 164 units, 2411 nodes, 2412 elements and one dataset 55
    (data at nodes) per step and field.

    ``steps``: ``[{"time", "label", "point": {name: values}, "cell": {name: values}}, ...]`` as in
    :mod:`flaap.io.export`; steps of modes also carry ``freq_hz`` and ``gen_mass``.  Values of the elements are written on
    the nodes of the element; where elements share nodes, every element gets nodes of its own, so nothing is averaged.
    ``displacement`` and ``rotation`` of a step become one 6-DOF vector.  Whole-number fields (ids) are left out; ``prop``
    (one number per element) is the property number of the elements.

    Analysis type: normal mode for ``time_name`` ``mode``; transient for ``t`` and ``cycle`` (time = seconds / share of the
    cycle); frequency response for ``k``, whose frequency field holds the reduced frequency (the ID lines say so); static
    otherwise."""
    points = np.asarray(points, float).reshape(-1, 3)
    cells = [np.asarray(c, int) for part in (quads, tris, lines) for c in np.asarray(part, int).tolist()]
    own = np.concatenate(cells) if cells else np.zeros(0, int)
    of = np.repeat(np.arange(len(cells)), [len(c) for c in cells]) if cells else np.zeros(0, int)
    on_cells = any(np.asarray(a).dtype.kind == "f" for s in steps for a in s.get("cell", {}).values())
    pick = np.arange(len(points))                                       # source point of every written node
    if on_cells and cells:
        if np.unique(own).size != own.size or own.size != len(points):   # shared nodes: one set per element
            pick, node_ids = own, None
            k = 0
            for i, c in enumerate(cells):
                cells[i] = np.arange(k, k + len(c))
                k += len(c)
            cell_of = of
        else:
            cell_of = np.empty(len(points), int)
            cell_of[own] = of
    ids = np.arange(1, len(pick) + 1) if node_ids is None else np.asarray(node_ids, int)
    if ids.size != len(pick) or np.unique(ids).size != ids.size or ids.min(initial=1) < 1:
        ids = np.arange(1, len(pick) + 1)
    code, desc = UNV_UNIT_CODES["si"]
    atype = {"mode": 2, "t": 4, "cycle": 4, "k": 5}.get(time_name, 1)

    with open(path, "w", encoding="ascii", errors="replace", newline="\n") as fh:
        def put(*rows):
            fh.write("\n".join(rows) + "\n")

        put("    -1", "   164", f"{code:10d}{desc:<20.20s}{2:10d}", _d25([1.0, 1.0, 1.0]), _d25([273.15]), "    -1")
        put("    -1", "  2411")
        for g, x in zip(ids, points[pick]):
            put(f"{int(g):10d}{1:10d}{1:10d}{11:10d}", _d25(x))
        put("    -1")
        if cells:
            put("    -1", "  2412")
            for i, c in enumerate(cells):
                d = {4: 94, 3: 91, 2: 21}[len(c)]
                pr = 1 if prop is None else int(prop[i])
                put(f"{i + 1:10d}{d:10d}{pr:10d}{1:10d}{7:10d}{len(c):10d}")
                if d in _BEAMS:
                    put(f"{0:10d}{1:10d}{1:10d}")
                put("".join(f"{int(ids[j]):10d}" for j in c))
            put("    -1")
        for n, s in enumerate(steps, 1):
            fields = {k: np.asarray(a)[pick] for k, a in s.get("point", {}).items()}
            if cells:
                fields.update({k: np.asarray(a)[cell_of] for k, a in s.get("cell", {}).items()
                               if np.asarray(a).dtype.kind == "f"})
            fields = {k: a.reshape(len(pick), -1).astype(float) for k, a in fields.items() if a.dtype.kind == "f"}
            if "displacement" in fields and "rotation" in fields:
                fields["displacement"] = np.hstack([fields["displacement"], fields.pop("rotation")])
            t = float(s.get("time", 0.0))
            for name, a in fields.items():
                nv = a.shape[1]
                char = {1: 1, 3: 2, 6: 3}.get(nv, 0)
                kind = 8 if name == "displacement" else 18 if "cp" in name.lower() else 0
                put("    -1", "    55", f"{name}: {s.get('label', '')}"[:80], str(title)[:80],
                    "frequency field = reduced frequency k = w b / U" if atype == 5 else "NONE", "NONE", "NONE",
                    f"{1:10d}{atype:10d}{char:10d}{kind:10d}{2:10d}{nv:10d}")
                if atype == 2:
                    put(f"{2:10d}{4:10d}{1:10d}{n:10d}",
                        _e13([s.get("freq_hz", 0.0), s.get("gen_mass", 0.0), 0.0, 0.0]))
                elif atype == 1:
                    put(f"{1:10d}{1:10d}{1:10d}", _e13([0.0]))
                else:
                    put(f"{2:10d}{1:10d}{1:10d}{n:10d}", _e13([t]))
                for g, row in zip(ids, a):
                    if np.all(np.isfinite(row)):                        # no value: the node is left out
                        put(f"{int(g):10d}", *(_e13(row[j:j + 6]) for j in range(0, nv, 6)))
                put("    -1")
    return str(path)
