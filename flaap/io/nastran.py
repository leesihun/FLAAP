"""MSC/NX Nastran readers: bulk-data GRIDs and SOL 103 ``.f06`` results.

Replaces ``read_f06.f90`` of the original program (which extracted the
T3 component of the eigenvectors from a fixed file layout) with a general
parser meant to take the ``.f06`` files of different Nastran versions and runs:

* Bulk data (:func:`read_bulk`): ``GRID``, ``GRDSET``, ``CORD1R/C/S`` and ``CORD2R/C/S`` in small-field,
  large-field (``GRID*``) or free-field (comma) format, with continuations and ``INCLUDE``, from a bulk
  data file (.bdf / .dat / ...) or from the sorted (numbered) or unsorted bulk data echo of an ``.f06``.
  GRID coordinates given in a local frame (CP) are converted to basic; output frames (CD, rectangular,
  cylindrical or spherical) are applied to the eigenvectors.
* :func:`read_eigenvalues` - the ``R E A L   E I G E N V A L U E S`` table (page breaks merged; with
  residual vectors the table "after augmentation" is used).
* :func:`read_eigenvectors` - ``R E A L   E I G E N V E C T O R   N O .`` blocks (SORT1, six components per
  grid, continuation pages merged).
* Several SOL 103 subcases: the first one is read unless ``subcase`` names another.
* :func:`read_f06_modal` - a :class:`~flaap.structures.modal.ModalModel`
  from the above (rigid-body modes skipped by frequency threshold,
  optional unit conversion and coordinate transform to the aero frame).
  Without a bulk data echo in the ``.f06`` (``ECHO = NONE``) the GRIDs come from ``bulk``, or from a bulk
  file with the same name next to the ``.f06`` (``run.bdf`` / ``run.dat`` / ... for ``run.f06``), else from
  another file in the same folder that has every eigenvector GRID (an .f06 of the same FE model run with the
  echo; :func:`sibling_grid_source`), with a warning.  GRIDs that the run's own deck does define win.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np

from ..structures.modal import ModalModel

_ECHO = re.compile(r"^\s*\d+-\s{8}")
_RULER = re.compile(r"^(.*?)\.\s+1\s+\.\.\s+2\s+\.\.")
_SPACED = re.compile(r"(?:[A-Z] ){4}[A-Z]")              # spaced f06 section titles: "R E A L   E I G E N ..."
_FLOAT = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")
_VROW = re.compile(r"^(?:[01](?=\s))?\s*(\d+)\s+(G|S)\s(.*)$")
_VROW_BAD = re.compile(r"^\s*\S+\s+G\s+[-+.\d]")            # a grid row whose grid id is not a number
_NAME = re.compile(r"^[A-Za-z][A-Za-z0-9]*\*?$")
BULK_EXTS = (".bdf", ".dat", ".nas", ".bulk", ".blk", ".fem", ".inp", ".nastran", ".bdf.txt")



def _idlist(ids) -> str:
    """Ids as plain numbers for a message ("5, 7"): no brackets, no numpy repr such as np.int64(5)."""
    return ", ".join(str(int(x)) if isinstance(x, (int, float)) or hasattr(x, "__int__") else str(x) for x in ids)

def _f(s: str) -> float:
    s = s.strip()
    if not s:
        return 0.0
    s = s.replace("D", "E").replace("d", "e")
    # Nastran shorthand exponents: 1.5-3 -> 1.5e-3
    m = re.match(r"^([+-]?\d*\.?\d*)([+-]\d+)$", s)
    if m and "e" not in s.lower() and re.search(r"\d", m.group(1)):     # not a plain "-1"
        return float(m.group(1) + "e" + m.group(2))
    return float(s)


def _int0(s: str) -> int:
    s = s.strip()
    return int(float(s)) if s else 0


_INCLUDE = re.compile(r"^\s*INCLUDE\s+['\"]?([^'\"]+?)['\"]?\s*$", re.I)


def _is_f06(path: str) -> bool:
    if path.lower().endswith(".f06"):
        return True
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            head = fh.read(65536)
    except OSError:
        return False
    return "N A S T R A N" in head or "E C H O" in head or ("PAGE" in head and "NASTRAN" in head.upper()
                                                                and "BEGIN BULK" not in head.upper())


def _f06_card_lines(path: str):
    """Card text of the bulk data echo of an .f06: numbered sorted echo (``  12-        GRID ...``) and the
    unsorted echo (cards aligned with the ``.   1  ..   2  ..`` ruler).  Stops after ENDDATA."""
    in_echo, col = False, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if "\f" in line:
                line = line.replace("\f", "")
            m = _ECHO.match(line)
            if m:
                card = line[m.end():].expandtabs(8)
                if card[:7].upper() == "ENDDATA":
                    return
                yield card
                continue
            if "B U L K   D A T A" in line:
                in_echo, col = True, None
                continue
            if not in_echo:
                continue
            r = _RULER.match(line)
            if r:
                col = len(r.group(1))
                continue
            if col is None or line[:1] == "1":                 # before the ruler / page header line
                continue
            card = line[col:].expandtabs(8)
            if card[:7].upper() == "ENDDATA" or "TOTAL COUNT" in line:
                return
            yield card


def _plain_lines(path: str):
    with open(path, encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n").replace("\f", "").expandtabs(8)   # a tab advances to the next 8-column field
            m = _ECHO.match(line)
            if m:
                line = line[m.end():]
            if line[:7].upper() == "ENDDATA":
                return
            yield line


def _find_include(path: str, name: str) -> str | None:
    """The file of ``INCLUDE 'name'`` in ``path``: relative to the including file, else the same file name
    (any case) in its folder (files uploaded or copied flat, e.g. ``Bulk/x.nas`` -> ``x.nas``)."""
    d = os.path.dirname(os.path.abspath(path))
    name = name.strip().replace("\\", "/")
    sub = os.path.normpath(os.path.join(d, name))
    if os.path.isfile(sub):
        return sub
    base = os.path.basename(name).lower()
    # Studio stores uploads under sanitised names (anything but letters, digits, . _ - becomes '_')
    flat = re.sub(r"[^a-z0-9._\-]+", "_", base).strip("._")
    try:
        for n in os.listdir(d):
            if n.lower() in (base, flat) and os.path.isfile(os.path.join(d, n)):
                return os.path.join(d, n)
    except OSError:
        pass
    return None


def _bulk_lines(path: str, _seen=None, _missing=None):
    """Yield bulk data lines (echo prefix removed, comments dropped).

    An .f06 contributes only the lines of its bulk data echo.  ``INCLUDE 'file'`` lines are followed (path
    relative to the including file, else the file name in its folder; each file is read once); includes that
    are not found are appended to ``_missing``.
    """
    _seen = set() if _seen is None else _seen
    _seen.add(os.path.abspath(path))
    for line in (_f06_card_lines(path) if _is_f06(path) else _plain_lines(path)):
        if "$" in line:
            line = line[:line.index("$")]
            if not line.strip():
                continue
        inc = _INCLUDE.match(line)
        if inc:
            sub = _find_include(path, inc.group(1))
            if sub is None:
                if _missing is not None:
                    _missing.append(inc.group(1).strip())
            elif sub not in _seen:
                yield from _bulk_lines(sub, _seen, _missing)
            continue
        yield line


def _cards(path: str, missing: list | None = None):
    """``[(NAME, [data fields...])]``: fixed small / large field and free-field cards with continuations
    (a continuation line starts with ``+``, ``*``, a blank first field or, free field, a comma)."""
    cards: list[tuple[str, list[str]]] = []
    for ln in _bulk_lines(path, _missing=missing):
        if not ln.strip():
            continue
        if "," in ln:
            tok = [t.strip() for t in ln.split(",")]
            head = tok[0].replace(" ", "")
            large = head.endswith("*")
            data = tok[1:5] if large else tok[1:9] + (tok[10:] if len(tok) > 10 else [])
            if head == "" or head[0] in "+*":
                if cards:
                    cards[-1][1].extend(data)
                continue
        else:
            head = ln[:8].replace(" ", "")
            if head.startswith("*"):                            # large-field continuation: 4 x 16 columns
                data = [ln[8 + 16 * k:24 + 16 * k] for k in range(4)]
            elif head.endswith("*"):                            # large-field card: 4 x 16 columns
                data = [ln[8 + 16 * k:24 + 16 * k] for k in range(4)]
            else:
                data = [ln[8 + 8 * k:16 + 8 * k] for k in range(8)]
            data = [d.strip() for d in data]
            if head == "" or head[0] in "+*":
                if cards:
                    cards[-1][1].extend(data)
                continue
        name = head.upper().rstrip("*")
        if not _NAME.match(head):
            name = "?"
        cards.append((name, data))
    return cards


# ------------------------------------------------------------------ cards given twice
#: cards that add something each time they are read: a second card with the same id counts double
ONE_PER_ID = frozenset(
    "CQUAD4 CQUADR CQUAD8 CTRIA3 CTRIAR CTRIA6 CSHEAR CBAR CBEAM CROD CONROD CTUBE CONM1 CONM2 CELAS1 CELAS2 CELAS3 "
    "CELAS4 CMASS1 CMASS2 CMASS3 CMASS4 CBUSH GENEL CTETRA CPENTA CHEXA CPYRAM".split())
#: cards kept by id, where the later one would replace the first without a word
SAME_PER_ID = frozenset(
    "GRID CORD2R CORD2C CORD2S MAT1 MAT2 MAT8 MAT9 PSHELL PCOMP PBAR PBARL PBEAM PBEAML PROD PTUBE PBUSH".split())
AERO_ONE_PER_ID = frozenset("CAERO1 CAERO2 CAERO3 CAERO4 CAERO5 CAERO7 BODY7 SPLINE1 SPLINE2 SPLINE3 SPLINE4 SPLINE5 "
                            "SPLINE6 SPLINE7".split())
AERO_SAME_PER_ID = frozenset("AEFACT SET1 PAERO1 PAERO2 PAERO3 PAERO4 PAERO5 AESURF FLFACT GRID CORD2R CORD2C "
                             "CORD2S".split())


def _same_fields(a, b) -> bool:
    def norm(d):
        out = []
        for x in d:
            try:
                out.append(_f(x))
            except ValueError:
                out.append(x.strip().upper())
        while out and out[-1] == "":
            out.pop()
        return out
    return norm(a) == norm(b)


def repeated_card(cards, once=ONE_PER_ID, same=SAME_PER_ID) -> str | None:
    """The message for the first cards of one id that stand in a deck more than once, or None.  ``once``: any second
    card with the id is an error (its mass or stiffness would count double); ``same``: only a second card with other
    values (the later one would replace the first).  Nastran stops on both.  ``cards``: ``(name, fields)``."""
    first, twice = {}, {}
    for name, d in cards:
        if (name not in once and name not in same) or not d or not d[0].strip():
            continue
        key = (name, d[0].strip())
        if key not in first:
            first[key] = d
        elif name in once or not _same_fields(first[key], d):
            twice.setdefault(name, []).append(key[1])
    if not twice:
        return None
    name, ids = next(iter(twice.items()))
    ids = list(dict.fromkeys(ids))
    n = sum(len(set(v)) for v in twice.values())
    why = "it would count twice" if name in once else "the two cards have different values"
    text = f"{name} {ids[0]} stands in the deck more than once ({why})"
    if n > 1:
        text += f"; {n} cards in all: " + ", ".join(
            f"{k} {', '.join(list(dict.fromkeys(v))[:3])}{', ...' if len(set(v)) > 3 else ''}" for k, v in
            list(twice.items())[:4])
    return text + ".  Keep one card per id; a file that is INCLUDEd twice does this too"


# ------------------------------------------------------------------ coordinate frames
@dataclass
class Frame:
    """A Nastran coordinate system: ``kind`` R / C / S, ``origin`` and ``R`` (rows = local x, y, z axes) in basic."""
    kind: str
    origin: np.ndarray
    R: np.ndarray

    def local_cart(self, p) -> np.ndarray:
        a, b, c = (float(x) for x in p)
        if self.kind == "C":                                    # (r, theta deg, z)
            t = np.radians(b)
            return np.array([a * np.cos(t), a * np.sin(t), c])
        if self.kind == "S":                                    # (r, theta deg from z, phi deg)
            t, f = np.radians(b), np.radians(c)
            return np.array([a * np.sin(t) * np.cos(f), a * np.sin(t) * np.sin(f), a * np.cos(t)])
        return np.array([a, b, c])

    def to_basic(self, p) -> np.ndarray:
        return self.origin + self.R.T @ self.local_cart(p)

    def axes_at(self, xb) -> np.ndarray:
        """Rows: unit vectors (in basic) of the frame's output components at the basic point ``xb``."""
        if self.kind == "R":
            return self.R
        x, y, z = self.R @ (np.asarray(xb, float) - self.origin)
        f = np.arctan2(y, x) if abs(x) + abs(y) > 0 else 0.0
        cf, sf = np.cos(f), np.sin(f)
        if self.kind == "C":
            e = np.array([[cf, sf, 0.0], [-sf, cf, 0.0], [0.0, 0.0, 1.0]])
        else:
            r = np.sqrt(x * x + y * y + z * z)
            t = np.arccos(np.clip(z / r, -1.0, 1.0)) if r > 0 else 0.0
            ct, st = np.cos(t), np.sin(t)
            e = np.array([[st * cf, st * sf, ct], [ct * cf, ct * sf, -st], [-sf, cf, 0.0]])
        return e @ self.R


def frame_fault(cid: int, frames: dict) -> str:
    """Why a coordinate system cannot serve a spline or a hinge line: it is missing, or it is not rectangular."""
    if cid not in frames:
        return f"coordinate system {cid} is not in the deck (a rectangular one is needed: CORD2R or CORD1R)"
    return f"coordinate system {cid} must be a rectangular one"


def _frame3(kind: str, a, b, c) -> Frame:
    """Frame from origin ``a``, a point ``b`` on the z axis and ``c`` in the xz plane (all basic)."""
    a, b, c = (np.asarray(p, float) for p in (a, b, c))
    ez = b - a
    if np.linalg.norm(ez) == 0:
        raise ValueError("coordinate frame with coincident points A and B")
    ez = ez / np.linalg.norm(ez)
    ey = np.cross(ez, c - a)
    if np.linalg.norm(ey) == 0:
        raise ValueError("coordinate frame with point C on the z axis")
    ey /= np.linalg.norm(ey)
    return Frame(kind, a, np.array([np.cross(ey, ez), ey, ez]))


BASIC = Frame("R", np.zeros(3), np.eye(3))


@dataclass
class BulkModel:
    """GRIDs (basic coordinates), their output frame ids (CD) and the coordinate frames of a bulk data deck."""
    grids: dict = field(default_factory=dict)           # id -> (3,) basic
    cd: dict = field(default_factory=dict)              # id -> CD (non-zero only)
    frames: dict = field(default_factory=dict)          # CID -> Frame (0 = basic)
    unresolved: dict = field(default_factory=dict)      # grid id -> CP whose frame is not defined
    source: str = ""
    missing_includes: list = field(default_factory=list)  # INCLUDE files that were not found
    elements: dict = field(default_factory=dict)        # "quads" / "tris" / "edges" -> [grid id tuples] (display)
    pids: dict = field(default_factory=dict)            # "quads" / "tris" -> property id per element (same order)


# element connectivity for display: card -> (kind, first grid field, number of grids)
_ELEMS = {"CQUAD4": ("quads", 2, 4), "CQUAD8": ("quads", 2, 4), "CQUADR": ("quads", 2, 4), "CSHEAR": ("quads", 2, 4),
          "CTRIA3": ("tris", 2, 3), "CTRIA6": ("tris", 2, 3), "CTRIAR": ("tris", 2, 3),
          "CBAR": ("edges", 2, 2), "CBEAM": ("edges", 2, 2), "CROD": ("edges", 2, 2), "CTUBE": ("edges", 2, 2),
          "CONROD": ("edges", 1, 2), "CBUSH": ("edges", 2, 2)}
# solid faces (local node indices) drawn as quads / tris
_SOLID = {"CHEXA": (8, [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)], []),
          "CPENTA": (6, [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)], [(0, 1, 2), (3, 4, 5)]),
          "CTETRA": (4, [], [(0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)])}


def read_bulk(path: str) -> BulkModel:
    """GRIDs, coordinate frames and (for display) element connectivity of a bulk data file or of the bulk
    data echo of an .f06."""
    raw_grid: dict[int, tuple[int, list[str], int]] = {}
    cord2: dict[int, tuple[str, int, list[float]]] = {}
    cord1: dict[int, tuple[str, tuple[int, int, int]]] = {}
    elems: dict[str, list] = {"quads": [], "tris": [], "edges": []}
    pids: dict[str, list] = {"quads": [], "tris": []}
    gcp, gcd = 0, 0
    missing: list[str] = []
    for name, d in _cards(path, missing):
        try:
            if name in _ELEMS:
                kind, i0, n = _ELEMS[name]
                g = tuple(int(x) for x in d[i0:i0 + n] if x)
                if len(g) == n:
                    elems[kind].append(g)
                    if kind in pids:
                        pids[kind].append(_int0(d[1]) if len(d) > 1 and d[1] else 0)
                continue
            if name in _SOLID:
                n, quads, tris = _SOLID[name]
                g = [int(x) for x in d[2:2 + n] if x]
                if len(g) == n:
                    p = _int0(d[1]) if len(d) > 1 and d[1] else 0
                    elems["quads"] += [tuple(g[k] for k in f) for f in quads]
                    elems["tris"] += [tuple(g[k] for k in f) for f in tris]
                    pids["quads"] += [p] * len(quads)
                    pids["tris"] += [p] * len(tris)
                continue
            if name == "GRID" and d and d[0]:
                d = d + [""] * (8 - len(d))
                raw_grid[int(d[0])] = (_int0(d[1]) if d[1] else None, d[2:5], _int0(d[5]) if d[5] else None)
            elif name == "GRDSET":
                d = d + [""] * (8 - len(d))
                gcp, gcd = _int0(d[1]), _int0(d[5])
            elif name in ("CORD2R", "CORD2C", "CORD2S") and d and d[0]:
                d = d + [""] * (11 - len(d))
                cord2[int(d[0])] = (name[-1], _int0(d[1]), [_f(x) for x in d[2:11]])
            elif name in ("CORD1R", "CORD1C", "CORD1S"):
                for k in (0, 4):
                    if len(d) > k + 3 and d[k]:
                        cord1[int(d[k])] = (name[-1], (int(d[k + 1]), int(d[k + 2]), int(d[k + 3])))
        except ValueError:
            continue                                     # a malformed card of a type we do not need
    bm = BulkModel(frames={0: BASIC}, source=path, missing_includes=missing,
                   elements={k: v for k, v in elems.items() if v},
                   pids={k: v for k, v in pids.items() if v})
    pending = {g: (gcp if cp is None else cp, xyz, gcd if cd is None else cd) for g, (cp, xyz, cd) in raw_grid.items()}
    for g, (_, _, cd) in pending.items():
        if cd:
            bm.cd[g] = cd
    progress = True
    while progress:
        progress = False
        for g in [g for g, (cp, _, _) in pending.items() if cp in bm.frames]:
            cp, xyz, _ = pending.pop(g)
            bm.grids[g] = bm.frames[cp].to_basic([_f(x) for x in xyz])
            progress = True
        for cid in [c for c, (_, rid, _) in cord2.items() if rid in bm.frames]:
            kind, rid, p = cord2.pop(cid)
            ref = bm.frames[rid]
            bm.frames[cid] = _frame3(kind, *(ref.to_basic(p[k:k + 3]) for k in (0, 3, 6)))
            progress = True
        for cid in [c for c, (_, gs) in cord1.items() if all(g in bm.grids for g in gs)]:
            kind, gs = cord1.pop(cid)
            bm.frames[cid] = _frame3(kind, *(bm.grids[g] for g in gs))
            progress = True
    bm.unresolved = {g: cp for g, (cp, _, _) in pending.items()}
    return bm


def read_grids(path: str) -> dict[int, np.ndarray]:
    """``{grid id: (x, y, z)}`` in basic coordinates of all GRID entries (CP frames applied)."""
    return dict(read_bulk(path).grids)


def read_cord2r(path: str) -> dict[int, np.ndarray]:
    """``{CID: 3x3 matrix whose rows are the unit x, y, z axes in basic}`` of the rectangular frames
    (CORD1R / CORD2R, nested RIDs resolved)."""
    return {c: f.R for c, f in read_bulk(path).frames.items() if c and f.kind == "R"}


# ------------------------------------------------------------------ f06 results
@dataclass
class Eigenvalues:
    mode: np.ndarray
    eigenvalue: np.ndarray
    omega: np.ndarray
    freq_hz: np.ndarray
    gen_mass: np.ndarray
    gen_stiff: np.ndarray
    subcase: int | None = None


@dataclass
class _F06Scan:
    tables: list = field(default_factory=list)          # {"sub", "tag", "rows"}
    sets: list = field(default_factory=list)            # {"sub", "vec": {mode: {gid: (6,)}}}
    sort2: bool = False


_SCAN_CACHE: dict = {}


def _bad_row(path: str, no: int, what: str):
    from .modal_import import BadRowError
    return BadRowError(f"{os.path.basename(path)} line {no}: {what} (the line is cut or damaged)")


def _scan_f06(path: str) -> _F06Scan:
    """One pass over the .f06: every real eigenvalue table and every set of real eigenvectors."""
    st = os.stat(path)
    key = (os.path.abspath(path), st.st_mtime_ns, st.st_size)
    if key in _SCAN_CACHE:
        return _SCAN_CACHE[key]
    sc = _F06Scan()
    sub = None                       # SUBCASE of the current page
    tab = None                       # eigenvalue table being read
    vset, vmode, last_mode = None, None, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for no, raw in enumerate(fh, 1):
            ln = raw.rstrip("\r\n")
            if "\f" in ln:
                ln = ln.replace("\f", "")
            if vmode is not None:
                m = _VROW.match(ln)
                if m:
                    if m.group(2) == "G":
                        v = [_f(x) for x in _FLOAT.findall(m.group(3))]
                        if len(v) != 6:
                            raise _bad_row(path, no, f"grid {m.group(1)} of mode {vmode} has {len(v)} of 6 values")
                        vset["vec"][vmode][int(m.group(1))] = np.array(v)
                    continue
                if _VROW_BAD.match(ln):
                    raise _bad_row(path, no, f"a row of mode {vmode} starts with {ln.split()[0]!r}, not a grid number")
            if "SUBCASE" in ln:
                m = re.search(r"SUBCASE\s+(\d+)", ln)
                if m:
                    sub = int(m.group(1))
            if "E I G E N" in ln:
                m = re.search(r"R E A L   E I G E N V E C T O R   N O \.\s+(\d+)", ln)
                if m:
                    k = int(m.group(1))
                    tab = None
                    if vset is None or (k != last_mode and k in vset["vec"]) or \
                            (k != last_mode and sub is not None and vset["sub"] is not None and sub != vset["sub"]):
                        vset = {"sub": sub, "vec": {}}
                        sc.sets.append(vset)
                    vset["vec"].setdefault(k, {})
                    vmode = last_mode = k
                    continue
                if "R E A L   E I G E N V A L U E S" in ln:
                    tab = {"sub": sub, "tag": None, "rows": []}
                    sc.tables.append(tab)
                    vmode = None
                    continue
            if "POINT-ID =" in ln:
                sc.sort2 = True
            if tab is not None:
                if "AUGMENTATION" in ln:
                    tab["tag"] = "after" if "AFTER" in ln else "before"
                    continue
                t = ln.split()
                if len(t) >= 7 and t[0].isdigit() and t[1].isdigit():
                    try:
                        row = [_f(x) for x in t[:7]]
                    except ValueError:
                        row = None
                    if row is not None:
                        if tab["rows"] and row[0] <= tab["rows"][-1][0]:     # numbering restarts: a new table
                            tab = {"sub": sub, "tag": None, "rows": []}
                            sc.tables.append(tab)
                        tab["rows"].append(row)
                        continue
            if _SPACED.search(ln):                       # any other section title ends both readers
                tab = None
                vmode = None
    sc.tables = [t for t in sc.tables if t["rows"]]
    # a table split over pages (header repeated) -> one table
    merged: list = []
    for t in sc.tables:
        p = merged[-1] if merged else None
        if p and p["sub"] == t["sub"] and p["tag"] == t["tag"] and t["rows"][0][0] == p["rows"][-1][0] + 1:
            p["rows"] += t["rows"]
        else:
            merged.append(t)
    sc.tables = merged
    _SCAN_CACHE.clear()
    _SCAN_CACHE[key] = sc
    return sc


def _select(sc: _F06Scan, path: str, subcase: int | None):
    """(eigenvalue table, eigenvector set, notes) of the requested subcase (default: the first)."""
    notes: list[str] = []
    tables = sc.tables
    if any(t["tag"] == "after" for t in tables):              # residual vectors: use the augmented table
        tables = [t for t in tables if t["tag"] != "before"]
    if not tables:
        raise ValueError(f"{path}: no 'R E A L   E I G E N V A L U E S' table - not a SOL 103 (normal modes) "
                         "result, or the run stopped before the eigenvalue extraction (see the f06 FATAL messages)")
    sets = [s for s in sc.sets if any(s["vec"].values())]
    if not sets:
        how = ("the eigenvectors are printed in SORT2 layout (POINT-ID = ...); request SORT1 output"
               if sc.sort2 else "request them with DISPLACEMENT(PRINT) = ALL (or VECTOR = ALL) in the case control")
        raise ValueError(f"{path}: eigenvalues found but no 'R E A L   E I G E N V E C T O R' output: {how}")
    subs_t = [t["sub"] for t in tables]
    subs_v = [s["sub"] for s in sets]
    if subcase is None:
        it, iv = 0, 0
    else:
        if subcase in subs_t and subcase in subs_v:
            it, iv = subs_t.index(subcase), subs_v.index(subcase)
        elif 1 <= subcase <= min(len(tables), len(sets)) and all(s is None for s in subs_t + subs_v):
            it = iv = subcase - 1
        else:
            have = sorted({s for s in subs_t if s is not None}) or list(range(1, len(tables) + 1))
            raise ValueError(f"{path}: no SOL 103 subcase {subcase}; the file has subcase(s) {_idlist(have)}")
    if len(tables) > 1 or len(sets) > 1:
        lab = [s if s is not None else i + 1 for i, s in enumerate(subs_t)]
        notes.append(f"the .f06 has {len(tables)} eigenvalue tables / {len(sets)} eigenvector sets "
                     f"(subcases {lab}); reading subcase {lab[it]} (key subcase to choose another)")
    return tables[it], sets[iv], notes


def _eigen(tab) -> Eigenvalues:
    a = np.array(tab["rows"], float)
    _, idx = np.unique(a[:, 0], return_index=True)
    a = a[np.sort(idx)]
    return Eigenvalues(a[:, 0].astype(int), a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6], tab["sub"])


def read_eigenvalues(path: str, subcase: int | None = None) -> Eigenvalues:
    """The real eigenvalue table (of ``subcase``, default the first; residual-vector runs: after augmentation)."""
    sc = _scan_f06(path)
    if sc.sets:
        return _eigen(_select(sc, path, subcase)[0])
    tables = sc.tables
    if any(t["tag"] == "after" for t in tables):
        tables = [t for t in tables if t["tag"] != "before"]
    if subcase is not None:
        tables = [t for t in tables if t["sub"] == subcase]
    if not tables:
        raise ValueError(f"{path}: no real eigenvalue table" + (f" for subcase {subcase}" if subcase else ""))
    return _eigen(tables[0])


def read_eigenvectors(path: str, subcase: int | None = None) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """``{mode: (grid ids (n,), values (n, 6))}`` of the grid points (scalar points are skipped)."""
    _, vset, _ = _select(_scan_f06(path), path, subcase)
    res = {}
    for k, d in vset["vec"].items():
        ids = np.array(sorted(d), int)
        res[k] = (ids, np.array([d[i] for i in ids]).reshape(-1, 6))
    return res


_WTMASS = re.compile(r"PARAM[\s,]+WTMASS[\s,]+([^\s,]+)", re.I)
_MASS_CACHE: dict = {}


def read_f06_mass(f06: str, bulk: str | None = None) -> dict:
    """Total mass from the GRID POINT WEIGHT GENERATOR table (PARAM,GRDPNT) and PARAM,WTMASS of a run.

    Returns ``{"gpwg_mass": M or None, "cg": [x, y, z] or None, "wtmass": w or None}``.  The GPWG table is
    printed in the *input* units (before WTMASS), so the mass in the units of the generalized masses (the
    solver mass unit) is ``M * w``; times ``mass_scale`` that is kg.  WTMASS is taken from the bulk echo, else
    from ``bulk`` / the companion bulk files.  Results are cached by file size and time."""
    try:
        st = os.stat(f06)
    except OSError:
        return {"gpwg_mass": None, "cg": None, "wtmass": None}
    key = (os.path.abspath(f06), st.st_size, st.st_mtime, bulk)
    if key in _MASS_CACHE:
        return dict(_MASS_CACHE[key])
    out: dict = {"gpwg_mass": None, "cg": None, "wtmass": None}
    rows: list[list[float]] = []
    stage = 0                                  # 1: inside a GPWG block, 2: reading the MASS AXIS rows
    with open(f06, "r", errors="replace") as fh:
        for ln in fh:
            if out["wtmass"] is None and "WTMASS" in ln.upper():
                m = _WTMASS.search(ln)
                if m:
                    try:
                        out["wtmass"] = _f(m.group(1))
                    except ValueError:
                        pass
            if out["gpwg_mass"] is not None:
                if out["wtmass"] is not None:
                    break
                continue
            if stage == 0 and "W E I G H T   G E N E R A T O R" in ln:
                stage = 1
            elif stage == 1 and "MASS AXIS SYSTEM" in ln:
                stage = 2
            elif stage == 2:
                t = ln.split()
                try:
                    rows.append([_f(x) for x in t[1:5]])
                except (ValueError, IndexError):
                    stage = 0
                    continue
                if len(rows) == 3:
                    out["gpwg_mass"] = rows[0][0]
                    out["cg"] = [rows[1][1], rows[0][2], rows[0][3]]   # x from the Y row, y and z from the X row
    if out["wtmass"] is None:
        for b in ([bulk] if bulk else []) + companion_bulk(f06):
            try:
                with open(b, "r", errors="replace") as fh:
                    for ln in fh:
                        m = _WTMASS.search(ln) if "WTMASS" in ln.upper() else None
                        if m:
                            out["wtmass"] = _f(m.group(1))
                            break
            except (OSError, ValueError):
                continue
            if out["wtmass"] is not None:
                break
    _MASS_CACHE[key] = dict(out)
    return out


def companion_bulk(f06: str) -> list[str]:
    """Bulk data files with the same name as the .f06 in its folder (``run.bdf``, ``run.dat``, ... for ``run.f06``)."""
    d = os.path.dirname(os.path.abspath(f06))
    stem = os.path.splitext(os.path.basename(f06))[0].lower()
    out = []
    try:
        names = sorted(os.listdir(d))
    except OSError:
        return out
    for ext in BULK_EXTS:
        for n in names:
            if n.lower() == stem + ext and os.path.abspath(os.path.join(d, n)) != os.path.abspath(f06):
                out.append(os.path.join(d, n))
    return out


_SIBLING_CACHE: dict = {}
_ECHO_TITLE = re.compile(r"B U L K\s+D A T A\s+E C H O")


def _has_bulk_echo(path: str, max_lines: int = 400_000) -> bool:
    """True when an .f06 prints its bulk data (sorted or unsorted echo) before the results."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for n, line in enumerate(fh):
                if _ECHO_TITLE.search(line) or _ECHO.match(line):
                    return True
                if n > max_lines or "E I G E N V A L U E" in line or "M O D E L   S U M M A R Y" in line:
                    return False
    except OSError:
        pass
    return False


def sibling_grid_source(f06: str, want: set, exclude=(), max_mb: float = 400.0) -> tuple[str | None, list[str]]:
    """Another file in the .f06's folder that has a GRID card for every one of the grid ids ``want``: an .f06
    of the same FE model run with the bulk data echo, or a bulk data file.  Returns ``(path, all matches)``;
    the match whose name shares the longest prefix with the .f06 is picked.  For runs with ``ECHO = NONE``
    whose own deck (or its INCLUDE files) is not at hand."""
    d = os.path.dirname(os.path.abspath(f06))
    skip = {os.path.abspath(f06)} | {os.path.abspath(e) for e in exclude if e}
    try:
        names = sorted(os.listdir(d))
    except OSError:
        return None, []
    cands = []
    for n in names:
        p = os.path.join(d, n)
        low = n.lower()
        if os.path.abspath(p) in skip or not os.path.isfile(p):
            continue
        if not (low.endswith(".f06") or low.endswith(BULK_EXTS)):
            continue
        st = os.stat(p)
        if st.st_size > max_mb * 2 ** 20:
            continue
        cands.append((p, st.st_mtime, st.st_size))
    key = (os.path.abspath(f06), hash(frozenset(want)), tuple(cands))
    if key in _SIBLING_CACHE:
        return _SIBLING_CACHE[key]
    stem = os.path.splitext(os.path.basename(f06))[0].lower()
    hits = []
    for p, _, _ in cands:
        if p.lower().endswith(".f06") and not _has_bulk_echo(p):
            continue
        try:
            bm = read_bulk(p)
        except Exception:  # noqa: BLE001 - an unreadable neighbour is not a GRID source
            continue
        if want.issubset(bm.grids):
            hits.append(p)
    pre = lambda p: len(os.path.commonprefix([stem, os.path.splitext(os.path.basename(p))[0].lower()]))  # noqa: E731
    best = max(hits, key=pre) if hits else None
    _SIBLING_CACHE[key] = (best, hits)
    return best, hits


def read_f06_modal(f06: str, bulk: str | None = None, nmodes: int | None = None,
                   skip_below_hz: float = 1e-3, length_scale: float = 1.0, mass_scale: float = 1.0,
                   transform: np.ndarray | None = None, origin=(0.0, 0.0, 0.0),
                   grid_ids=None, rigid: bool = False, subcase: int | None = None, log=None) -> ModalModel:
    """Modal model from a SOL 103 ``.f06`` (+ GRIDs from ``bulk``, the f06 echo or a same-name bulk file).

    ``length_scale`` / ``mass_scale`` convert the Nastran units to SI (e.g.
    mm-tonne: ``length_scale=1e-3``, ``mass_scale=1e3``); mode shapes are
    rescaled to stay consistent with the generalized masses.
    ``transform`` (3x3) maps Nastran basic axes to the aero frame (applied
    to coordinates, translations and rotations); ``origin`` is subtracted
    from the coordinates after scaling.
    GRID coordinates in a local frame (CP) are converted to basic, and eigenvectors of grids with an output
    frame (CD: rectangular, cylindrical or spherical) are rotated to basic axes.
    ``nmodes`` counts the elastic modes.  ``rigid=True`` keeps the rigid-body modes of a free-free
    run (frequency below ``skip_below_hz``) in front of them, with exactly zero stiffness
    (free-flying flutter / trim); the six vectors are an arbitrary mass-orthonormal basis of the
    rigid-body motions.  With rigid modes, grids that do not move in any mode (orphan grids that
    no element connects) are dropped, since they would corrupt the spline.
    ``subcase`` picks one of several SOL 103 subcases (SUBCASE id; default the first).
    ``log`` (callable) receives notes on what was read (bulk source, subcases, missing data).
    """
    say = log if log is not None else (lambda s: None)
    tab, vset, notes = _select(_scan_f06(f06), f06, subcase)
    ev = _eigen(tab)
    vecs = vset["vec"]
    listed = set(ev.mode.tolist())
    gap = [k for k in sorted(vecs) if vecs[k] and k not in listed]
    if gap:
        many = len(gap) > 1
        msg = (f"{os.path.basename(f06)}: mode{'s' if many else ''} {_idlist(gap)} {'have' if many else 'has'} a shape "
               f"but no readable row in the table of real eigenvalues")
        if any(ev.mode[0] < k < ev.mode[-1] for k in gap):            # a row inside the table is gone
            from .modal_import import BadRowError
            raise BadRowError(msg + " (the line is cut or damaged)")
        from ..notices import warn
        warn(msg + "; left out")
    for n in notes:
        say(f"  nastran: {n}")
    neg = [int(m) for m, lam, f in zip(ev.mode, ev.eigenvalue, ev.freq_hz) if lam < 0 and f >= skip_below_hz]
    if neg:
        say(f"  nastran: WARNING modes {neg} have negative eigenvalues above {skip_below_hz} Hz "
            "(mechanism / insufficient constraints?); they are read as elastic modes of frequency |f|")
    elastic = [i for i, f in enumerate(ev.freq_hz) if f >= skip_below_hz and int(ev.mode[i]) in vecs]
    nolist = [int(ev.mode[i]) for i, f in enumerate(ev.freq_hz) if f >= skip_below_hz and int(ev.mode[i]) not in vecs]
    if nolist:
        say(f"  nastran: {len(nolist)} elastic mode(s) without printed eigenvectors are skipped: "
            f"{nolist[:10]}{' ...' if len(nolist) > 10 else ''}")
    if nmodes is not None:
        if 0 < len(elastic) < int(nmodes):                # fewer elastic modes in the file than asked for
            from ..notices import warn
            from ..structures.modal import note_mode_count
            msg = (f"{os.path.basename(f06)}: nmodes {int(nmodes)} requested but the .f06 holds only "
                   f"{len(elastic)} elastic modes with eigenvectors (n_modes_returned = {len(elastic)}); the "
                   f"analysis uses those {len(elastic)}")
            say(f"  nastran: WARNING {msg}")
            warn(msg, stacklevel=2)
            note_mode_count(int(nmodes), len(elastic))
        elastic = elastic[:nmodes]
    if not elastic:
        raise ValueError(f"{f06}: no elastic modes with eigenvectors (frequencies "
                         f"{', '.join(f'{f:.3g}' for f in ev.freq_hz[:8])} Hz; threshold {skip_below_hz} Hz)")
    available_rigid = [i for i, f in enumerate(ev.freq_hz) if f < skip_below_hz and int(ev.mode[i]) in vecs]
    if available_rigid and not rigid:
        say(f"  nastran: WARNING {len(available_rigid)} rigid-body modes are omitted (rigid_modes false). "
            "This elastic-only model cannot assess body-freedom flutter; use rigid_modes true and a verified "
            "free-flight setup for rigid-elastic coupling")
    rig = available_rigid if rigid else []
    keep = rig + elastic
    # grids printed in any kept mode (DISP = SET may differ per mode in odd runs: zero-filled below)
    ids0 = np.array(sorted(set().union(*(vecs[int(ev.mode[i])].keys() for i in keep))), int)

    # ---- GRID coordinates: bulk file, the f06 echo, or a same-name bulk file next to the f06
    tried = []                                  # (source, GRID cards, eigenvector grids found, missing includes)
    srcs = ([bulk] if bulk else []) + [f06] + companion_bulk(f06)
    srcs = [s for i, s in enumerate(srcs) if s and os.path.abspath(s) not in {os.path.abspath(t) for t in srcs[:i]}]
    want = set(ids0.tolist())
    bm, best = None, None
    for src in srcs:
        cand = read_bulk(src)
        hit = len(want.intersection(cand.grids)) + len(want.intersection(cand.unresolved))
        tried.append((src, len(cand.grids) + len(cand.unresolved), hit, cand.missing_includes))
        if hit and (best is None or hit > best[1]):
            best = (cand, hit)
        if hit == len(want):
            break
    own = None                                  # the run's own (incomplete) deck: its GRIDs take precedence
    if best is not None:
        bm, hit = best
        if hit < len(want) and bm.missing_includes:      # a deck whose INCLUDEd bulk data is not there
            own, bm = bm, None
    if (bm is None or best[1] < len(want)) and not bulk:
        # ECHO = NONE and no complete deck: another file of the same FE model in the folder (f06 with echo)
        alt, hits = sibling_grid_source(f06, want, exclude=srcs)
        if alt is not None:
            if bm is not None and own is None:
                own = bm
            bm = read_bulk(alt)
            say(f"  nastran: WARNING {os.path.basename(f06)} has no GRID coordinates (ECHO = NONE); all "
                f"{len(want)} eigenvector GRIDs taken from {os.path.basename(alt)} in the same folder"
                + (f" (also complete: {', '.join(os.path.basename(h) for h in hits if h != alt)})" if len(hits) > 1 else "")
                + ". Check that it is the same FE model, or set bulk_file.")
            if own is not None:                  # overlay the GRIDs the run's own deck does define
                upd = {g: x for g, x in own.grids.items() if g in want}
                diff = [(g, x - bm.grids[g]) for g, x in upd.items() if np.linalg.norm(x - bm.grids[g]) > 1e-6]
                bm.grids.update(upd)
                for g in upd:
                    if g in own.cd:
                        bm.cd[g] = own.cd[g]
                    else:
                        bm.cd.pop(g, None)
                bm.frames = {**own.frames, **bm.frames}         # frames the other file lacks (own CDs)
                if upd:
                    say(f"  nastran: {len(upd)} GRID(s) taken from the run's own deck {os.path.basename(own.source)}"
                        + (f"; they differ from {os.path.basename(alt)}: "
                           + ", ".join(f"GRID {g} by ({d[0]:.4g}, {d[1]:.4g}, {d[2]:.4g})" for g, d in diff[:8])
                           + (" ..." if len(diff) > 8 else "") if diff else ""))
            tried.append((alt, len(bm.grids), len(want), []))

    def _tried():
        out = []
        for s, n, h, miss in tried:
            t = f"{os.path.basename(s)}: {n} GRID cards, {h} of the {ids0.size} eigenvector grids"
            if miss:
                t += (f"; its INCLUDE file(s) {', '.join(repr(x) for x in miss[:6])}{' ...' if len(miss) > 6 else ''}"
                      f" were not found next to it")
            out.append(t)
        return "; ".join(out)

    if bm is None:
        miss = [m for *_, ms in tried for m in ms]
        hint = (" Put the INCLUDE files where the deck expects them (relative to it, or the same file names in its "
                "folder; in Studio drop them together with the .bdf)." if miss else "")
        raise ValueError(f"no grid coordinates for the {ids0.size} eigenvector grids ({_tried()}).{hint} The f06 only "
                         "carries GRID coordinates when the run echoes the bulk data (ECHO = SORT, not ECHO = NONE); "
                         "otherwise give bulk_file = the .bdf / .dat with the GRID cards (or an f06 of the same FE "
                         "model that has the echo), or put it next to the .f06 under the same name.")
    if bm.missing_includes:
        say(f"  nastran: WARNING INCLUDE file(s) not found in {bm.source}: {bm.missing_includes}")
    if bm.source != f06:
        say(f"  nastran: GRID coordinates from {bm.source}" + ("" if bulk else " (the .f06 has no bulk data echo)"))
    elif bulk:
        say(f"  nastran: bulk_file {bulk} does not hold the eigenvector grids; GRIDs from the .f06 bulk data echo")
    bad = sorted({cp for g, cp in bm.unresolved.items() if g in set(ids0.tolist())})
    if bad:
        raise ValueError(f"{bm.source}: GRIDs use coordinate frame(s) {_idlist(bad)} (CP) that are not defined "
                         "(CORD1R/C/S or CORD2R/C/S cards with a frame or grids that can be resolved)")
    grids = bm.grids
    if grid_ids is not None:
        ids = np.asarray(grid_ids, int)
    else:
        ids = np.array([g for g in ids0 if g in grids], int)
        if ids.size < ids0.size:
            say(f"  nastran: {ids0.size - ids.size} of {ids0.size} eigenvector grids have no GRID card in "
                f"{bm.source} and are dropped")
    if ids.size == 0:
        raise ValueError(f"no grid coordinates: none of the {ids0.size} eigenvector grids is among the "
                         f"{len(grids)} GRID cards of {bm.source}")
    cds = {int(g): bm.cd[int(g)] for g in ids if int(g) in bm.cd}
    unknown = sorted({cd for cd in cds.values() if cd not in bm.frames})
    if unknown:
        raise ValueError(f"GRID output frames {_idlist(unknown)} (CD) are not defined in {bm.source} "
                         "(CORD1R/C/S or CORD2R/C/S cards)")
    T = np.eye(3) if transform is None else np.asarray(transform, float)
    xyz = np.array([grids[int(g)] for g in ids], float)
    nodes = (xyz * length_scale) @ T.T - np.asarray(origin, float)
    rot = {r: bm.frames[cds[int(g)]].axes_at(xyz[r]) for r, g in enumerate(ids) if int(g) in cds}
    nm = len(keep)
    sh = np.zeros((ids.size, 6, nm))
    nmiss = 0
    for c, i in enumerate(keep):
        d = vecs[int(ev.mode[i])]
        rows = np.zeros((ids.size, 6))
        for r, g in enumerate(ids):
            v = d.get(int(g))
            if v is None:
                nmiss += 1
            else:
                rows[r] = v
        for r, A in rot.items():                       # eigenvectors are printed in the grid's output frame (CD)
            rows[r, :3] = A.T @ rows[r, :3]
            rows[r, 3:] = A.T @ rows[r, 3:]
        sh[:, :3, c] = rows[:, :3] @ T.T * length_scale
        sh[:, 3:, c] = rows[:, 3:] @ T.T
    if nmiss:
        from ..notices import warn
        from .modal_import import missing_rows
        warn(missing_rows({int(ev.mode[i]): set(vecs[int(ev.mode[i])]) & set(ids.tolist()) for i in keep},
                          "shape values of grid") or f"{nmiss} grid / mode rows of the shapes are missing; they are "
                                                     "taken as zero")
    if cds:
        kinds = sorted({bm.frames[c].kind for c in cds.values()})
        say(f"  nastran: {len(cds)} grids with output frames (CD, CORD*{'/'.join(kinds)}) rotated to basic")
    if rig:                                   # free-free + rigid modes: a grid with no motion at all is an orphan
        live = np.abs(sh).max(axis=(1, 2)) > 0.0      # (unconnected / auto-SPC'd grid): drop it
        if not live.all():
            nodes, sh, ids = nodes[live], sh[live], ids[live]
    gm = ev.gen_mass[keep] * mass_scale * length_scale ** 2
    if np.any(gm <= 0):
        raise ValueError(f"{f06}: non-positive generalized mass for mode(s) "
                         f"{_idlist([int(ev.mode[i]) for i, g in zip(keep, gm) if g <= 0])}")
    om = np.abs(ev.omega[keep]).copy()
    om[:len(rig)] = 0.0
    mm = ModalModel(nodes, sh, om, gm, name="nastran",
                    labels=[f"{'rigid' if i in rig else 'mode'}{int(ev.mode[i])}" for i in keep],
                    node_ids=ids)
    mm.grid_source, mm.file_scales = bm.source, (length_scale, mass_scale)      # for io.mass_matrix
    # element connectivity in node-index space (display only: quads / tris / edges among the kept grids)
    pos = {int(g): r for r, g in enumerate(ids)}
    mm.elements = {}
    for k, v in bm.elements.items():
        pids = bm.pids.get(k)
        ok = [all(g in pos for g in e) for e in v]
        el = [[pos[g] for g in e] for e, o in zip(v, ok) if o]
        if el:
            mm.elements[k] = el
            if pids is not None and len(pids) == len(v):     # property id per element (part split by PSHELL)
                mm.elements[k[:-1] + "_pid"] = [p for p, o in zip(pids, ok) if o]
    return mm


class SplineSets(dict):
    """``{CAERO id: grid ids}`` (the union of the SET1 grids of every spline of that panel) with the spline
    regions kept: ``pieces[id]`` = list of ``{"kind": "spline" | "attach", "eid", "boxes", "grids", "grid"}``
    (``boxes``: ``None`` = the whole panel, else a list of (strip, chord) box indices of the panel, 0-based, chordwise
    first as Nastran / ZAERO number the boxes); ``layout[id]`` = (number of strips, number of chordwise boxes) of
    the panel when the deck gives it (CAERO1 NSPAN / NCHORD, CAERO7 NSPAN - 1 / NCHORD - 1)."""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.pieces: dict[int, list[dict]] = {}
        self.layout: dict[int, tuple[int, int]] = {}


def _ints(tokens) -> list[int]:
    try:
        return [int(x) for x in _expand_set1([t for t in tokens if t])]
    except ValueError:
        return []


def read_spline_sets(path: str) -> "SplineSets":
    """``{CAERO1 element id: grid ids}`` from the ``SPLINE1/2/4`` / ``SET1`` cards of a bulk file (a
    :class:`SplineSets`, which also keeps each spline's box region and the ZAERO ``ATTACH`` regions).

    A ZAERO input deck works too: its ``SPLINE1`` names a ``PANLST1/2/3`` (SETK) of ``CAERO7`` macro
    elements, and the returned keys are then the ``CAERO7`` WIDs.  Follows ``INCLUDE``.  Nastran ``SPLINE1`` /
    ``SPLINE2`` / ``SPLINE4`` carry the CAERO1 id in field 3 and the structural ``SET1`` (SETG) in field 6.
    Repeated ``SET1`` / ``PANLST`` ids accumulate (ZAERO); ``SETADD`` is expanded.  Several splines on one panel
    each keep their own box range (Nastran SPLINE1/2 BOX1-BOX2; ZAERO PANLST1 rectangle, PANLST2 list, PANLST3
    whole macro element).  Fixed-field and comma-separated cards are supported; continuation lines start with a
    blank, ``+`` or ``*`` in field 1.
    """
    cards: list[list[str]] = []
    for ln in _bulk_lines(path):
        if not ln.strip():
            continue
        if ln[0] in " +*" and cards:
            cards[-1] += _split_fields(ln, cont=True)
        else:
            cards.append(_split_fields(ln))
    sets: dict[int, list[str]] = {}
    setadd: dict[int, list[int]] = {}
    caero7: dict[str, int] = {}                       # ZAERO macro-element label -> WID
    out = SplineSets()
    zaero = False
    for c in cards:
        name = c[0].upper().rstrip("*") if c else ""
        if name == "SET1" and len(c) > 1 and c[1]:
            sets.setdefault(int(c[1]), []).extend(t for t in c[2:] if t)
        elif name == "SETADD" and len(c) > 1 and c[1]:
            setadd.setdefault(int(c[1]), []).extend(int(t) for t in c[2:] if t)
        elif name in ("CAERO7", "BODY7") and len(c) > 2 and c[1] and c[2]:
            caero7[c[2].upper()] = int(c[1])
            zaero = True
            if name == "CAERO7" and len(c) > 5:
                try:
                    out.layout[int(c[1])] = (int(c[4]) - 1, int(c[5]) - 1)
                except ValueError:
                    pass
        elif name == "CAERO1" and len(c) > 5 and c[1]:
            try:
                if int(c[4] or 0) > 0 and int(c[5] or 0) > 0:
                    out.layout[int(c[1])] = (int(c[4]), int(c[5]))
            except ValueError:
                pass

    def grids(sid, seen=()):
        if sid in setadd and sid not in seen:
            g = [grids(s, seen + (sid,)) for s in setadd[sid]]
            return np.unique(np.concatenate([x for x in g if x is not None and x.size] or [np.zeros(0, int)]))
        return _expand_set1(sets[sid]) if sid in sets else None

    def box_ij(wid, b):
        lay = out.layout.get(wid)
        if lay is None:
            return None
        return divmod(int(b) - int(wid), lay[1])

    def rect(wid, b1, b2):
        lay = out.layout.get(wid)
        if lay is None or b2 < b1:
            return None
        (i1, j1), (i2, j2) = box_ij(wid, b1), box_ij(wid, b2)
        return [(i, j) for i in range(i1, i2 + 1) for j in range(j1, j2 + 1)]

    panlst: dict[int, list[tuple[int, list | None]]] = {}   # ZAERO PANLST id -> [(WID, boxes or None)]
    if zaero:
        for c in cards:
            name = c[0].upper().rstrip("*") if c else ""
            if name not in ("PANLST1", "PANLST2", "PANLST3") or len(c) < 3 or not c[1]:
                continue
            lst = panlst.setdefault(int(c[1]), [])
            if name == "PANLST3":
                lst += [(caero7[t.upper()], None) for t in c[2:] if t and t.upper() in caero7]
            elif c[2]:
                wid = int(c[2])
                if name == "PANLST1" and len(c) > 4 and c[3] and c[4]:
                    lst.append((wid, rect(wid, int(c[3]), int(c[4]))))
                else:
                    bx = _ints(c[3:])
                    lst.append((wid, [box_ij(wid, b) for b in bx] if bx and wid in out.layout else None))

    def add(wid, kind, eid, boxes, g=None, grid=None):
        out.pieces.setdefault(wid, []).append({"kind": kind, "eid": eid, "boxes": boxes, "grids": g, "grid": grid})
        if kind == "spline" and g is not None:
            out[wid] = np.unique(np.concatenate([out[wid], g])) if wid in out else np.asarray(g, int)

    for c in cards:
        name = c[0].upper().rstrip("*") if c else ""
        if zaero and name == "ATTACH" and len(c) > 4 and c[3] and c[4]:
            # ZAERO ATTACH EID MODEL SETK IDGRID: the boxes of SETK move rigidly with grid IDGRID
            for wid, boxes in panlst.get(int(c[3]), []):
                add(wid, "attach", int(c[1] or 0), boxes, grid=int(c[4]))
            continue
        if name not in ("SPLINE1", "SPLINE2", "SPLINE3", "SPLINE4") or len(c) <= 5:
            continue
        if zaero:
            # ZAERO: SPLINE1/3 EID MODEL CP SETK SETG ..., SPLINE2 EID MODEL SETK SETG ... (beam: bodies);
            # SETK names a PANLST1/2/3 of CAERO7 macro elements
            setk, setg = (c[3], c[4]) if name == "SPLINE2" else (c[4], c[5])
            if setk and setg and int(setk) in panlst:
                g = grids(int(setg))
                if g is None:
                    continue
                for wid, boxes in panlst[int(setk)]:
                    add(wid, "spline", int(c[1] or 0), boxes, g)
            continue
        if not (c[2] and c[5]):
            continue
        caero, setg = int(c[2]), int(c[5])
        g = grids(setg)
        if g is None:
            continue
        boxes = None
        if name in ("SPLINE1", "SPLINE2") and c[3] and c[4]:
            try:
                boxes = rect(caero, int(c[3]), int(c[4]))
                n_all = out.layout[caero][0] * out.layout[caero][1] if caero in out.layout else 0
                if boxes is not None and len(boxes) == n_all:
                    boxes = None
            except (ValueError, KeyError):
                boxes = None
        add(caero, "spline", int(c[1] or 0), boxes, g)
    return out


def _split_fields(ln: str, cont: bool = False) -> list[str]:
    if "," in ln:
        f = [t.strip() for t in ln.split(",")]
        return f[1:] if cont else f
    f = [ln[i * 8:(i + 1) * 8].strip() for i in range(0, 10)]
    return f[1:9] if cont else f[:9]


def _expand_set1(tokens: list[str]) -> np.ndarray:
    ids: list[int] = []
    i = 0
    while i < len(tokens):
        if i + 2 < len(tokens) and tokens[i + 1].upper() == "THRU":
            ids += list(range(int(tokens[i]), int(tokens[i + 2]) + 1))
            i += 3
        else:
            ids.append(int(tokens[i]))
            i += 1
    return np.array(ids, int)
