"""Nastran binary OUTPUT2 file (``.op2``) modal data (``structure nastran_op2``).

Native reader - supported subset
    * 32-bit little-endian OP2 as written by MSC / NX Nastran with ``PARAM,POST,-1`` (or ``-2``): Fortran
      records, the ``NASTRAN FORT TAPE ID CODE`` header (optional) and data blocks ("tables") of the form
      name / trailer / sub-header / records ``-3, -4, ...``;
    * ``OUGV1`` (also ``OUG1``, ``BOUGV1``, ``OPHIG``, ``BOPHIG``): real eigenvectors in SORT1 - approach code
      2 (real eigenvalues), table code 7, 8 words per grid (``id*10 + device``, point type, 6 single-precision
      values); mode number and eigenvalue from the identification record; scalar points are skipped;
    * ``LAMA``: the real eigenvalue summary (7 words per mode) for the generalized masses;
    * ``GEOM1`` / ``GEOM1S``: ``GRID`` (8-word single-precision and 11-word double-precision records),
      ``CORD2R/C/S`` and ``CORD1R/C/S`` - CP and CD frames are handled like the ``.f06`` reader;
    * ``GEOM2`` / ``GEOM2S``: CQUAD4, CTRIA3, CBAR, CBEAM, CROD, CHEXA, CPENTA, CTETRA connectivity (display).
    Everything else (stresses, forces, energies, property tables, ...) is skipped.

Not supported by the native reader (clear error, never a guess): 64-bit and big-endian files, SORT2 and complex
eigenvectors (use the punch file for those), matrices written by DMAP ``OUTPUT2`` (use ``.op4``), solver-
specific variants whose record structure differs.  With ``backend="auto"`` such a file is passed to pyNastran
when that package is installed (optional; ``backend="pynastran"`` forces it).

Sources of the layout: the "OUTPUT2 data block descriptions" of the MSC / NX Nastran DMAP Programmer's Guide as
implemented by the open-source pyNastran reader, and solver-written files of the pyNastran model collection
(MSC Nastran 2005 and NX Nastran 10.1), against which this reader is checked.

Without geometry in the file (``PARAM,OGEOM,NO``) the GRIDs come from a bulk data file (``bulk``, or the
same-name file next to the ``.op2``).  Generalized masses: ``LAMA``, else the ``.f06`` of the run
(``frequency_file`` or same name), else the rule of :func:`flaap.io.modal_import.resolve_gen_mass`.
"""
from __future__ import annotations

import os
import struct

import numpy as np

from ..structures.modal import ModalModel
from .modal_import import ImportFormatError, pick_modes, resolve_gen_mass
from .nastran import BASIC, BulkModel, _frame3
from .nastran_pch import companion_f06, f06_gen_mass, find_bulk, grid_modal

__all__ = ["read_op2_modal", "write_op2", "probe_op2", "scan_op2"]

_TAPE = b"NASTRAN FORT TAPE ID CODE - "
_EIGVEC_TABLES = ("OUG", "BOUG", "OPHIG", "BOPHIG")
# GEOM2 record key -> (display kind, words per element, node word offsets)
_GEOM2 = {(2958, 51, 177): ("quads", 14, (2, 3, 4, 5)), (5959, 59, 282): ("tris", 13, (2, 3, 4)),
          (2408, 24, 180): ("edges", 16, (2, 3)), (5408, 54, 261): ("edges", 18, (2, 3)),
          (3001, 30, 48): ("edges", 4, (2, 3)),
          (7308, 73, 253): ("hexa", 22, tuple(range(2, 10))), (4108, 41, 280): ("penta", 17, tuple(range(2, 8))),
          (5508, 55, 217): ("tetra", 12, tuple(range(2, 6)))}
_HEXA = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
_CORD_KIND = {1: "R", 2: "C", 3: "S"}
_HINT = ("FLAAP's native OP2 reader covers 32-bit little-endian MSC / NX files with real SORT1 eigenvectors "
         "(PARAM,POST,-1). Alternatives: structure nastran with the .f06, structure nastran_pch with the punch "
         "file, or install pyNastran (optional backend)")


class _Unsupported(ImportFormatError):
    """A file the native reader does not cover (candidate for the pyNastran backend)."""


class _Reader:
    def __init__(self, path: str):
        try:
            with open(path, "rb") as fh:
                self.b = fh.read()
        except OSError as exc:
            raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
        self.path = path
        self.pos = 0
        self.n = len(self.b)
        b = self.b
        if self.n < 24:
            raise ImportFormatError(f"{path}: {'empty file' if self.n == 0 else 'too short for an OP2 file'}")
        if b[:8] == b"\x08\x00\x00\x00\x00\x00\x00\x00":
            raise _Unsupported(f"{path}: 64-bit OP2 (8-byte record markers). {_HINT}")
        if b[:4] == b"\x00\x00\x00\x04":
            raise _Unsupported(f"{path}: big-endian OP2. {_HINT}")
        if b[:4] != b"\x04\x00\x00\x00":
            txt = b[:200].decode("latin-1", "replace")
            what = "a text file" if all(c in "\r\n\t" or " " <= c < "\x7f" for c in txt) else "not a Fortran binary file"
            raise ImportFormatError(f"{path}: it is {what}, but an OP2 starts with a 4-byte record marker")

    def _bad(self, what: str):
        return _Unsupported(f"{self.path}: unexpected OP2 record structure at byte {self.pos} ({what}). {_HINT}")

    def marker(self) -> int:
        if self.pos + 12 > self.n:
            raise self._bad("file ends inside a table")
        a, v, c = struct.unpack_from("<3i", self.b, self.pos)
        if a != 4 or c != 4:
            raise self._bad("a 4-byte marker record was expected")
        self.pos += 12
        return v

    def peek(self) -> int:
        if self.pos + 12 > self.n:
            return 0
        a, v, c = struct.unpack_from("<3i", self.b, self.pos)
        return v if a == 4 and c == 4 else 0

    def block(self, nwords: int) -> bytes:
        if self.pos + 4 > self.n:
            raise self._bad("file ends inside a table")
        (ln,) = struct.unpack_from("<i", self.b, self.pos)
        end = self.pos + 4 + ln
        if ln != 4 * nwords or end + 4 > self.n or struct.unpack_from("<i", self.b, end)[0] != ln:
            raise self._bad(f"a data record of {nwords} words was expected")
        d = self.b[self.pos + 4:end]
        self.pos = end + 4
        return d

    def record(self) -> bytes:
        m = self.marker()
        if m <= 0:
            raise self._bad("a data record was expected")
        return self.block(m)

    def header(self) -> str:
        """Skip the tape label when there is one (``PARAM,POST,-1``); returns the label."""
        if self.peek() != 3:
            return ""
        self.marker()
        self.block(3)
        m = self.marker()
        tape = self.block(m)
        if not tape.startswith(_TAPE[:12]):
            raise self._bad("no 'NASTRAN FORT TAPE ID CODE' header")
        m = self.marker()
        label = self.block(m).decode("latin-1", "replace").strip()
        if self.marker() != -1 or self.marker() != 0:
            raise self._bad("header end")
        return label

    def tables(self):
        """Yield ``(name, records iterator)``; the iterator must be exhausted before the next table."""
        while self.pos < self.n:
            m = self.marker()
            if m == 0:                                   # end-of-data marker
                return
            if m < 0:
                raise self._bad("a table name was expected")
            name = self.block(m)[:8].decode("latin-1", "replace").strip()
            if self.marker() != -1:
                raise self._bad(f"table {name}: trailer")
            self.record()
            if (self.marker(), self.marker()) != (-2, 1) or self.marker() not in (0, 1):
                raise self._bad(f"table {name}: sub-header")
            self.record()
            yield name, self._records(name)

    def _records(self, name: str):
        it = -3
        while True:
            a, b = self.marker(), self.marker()
            c = self.marker()
            if a != it or b != 1 or c not in (0, 1):
                raise self._bad(f"table {name}: record {-it - 2} (a matrix or an unsupported table layout)")
            m = self.marker()
            if m == 0:
                return
            parts = []
            while True:
                if m < 0:
                    raise self._bad(f"table {name}: record length")
                parts.append(self.block(m))
                if self.peek() > 0:
                    m = self.marker()
                else:
                    break
            yield b"".join(parts)
            it -= 1


def _geom1(recs, sc: dict):
    for rec in recs:
        if len(rec) < 12:
            continue
        key = struct.unpack_from("<3i", rec)
        body = rec[12:]
        nw = len(body) // 4
        if key[:2] == (4501, 45):
            if key[2] == 1 and nw % 8 == 0:
                a = np.frombuffer(body, dtype=np.dtype([("i", "<i4", 2), ("x", "<f4", 3), ("j", "<i4", 3)]))
            elif nw % 11 == 0:
                a = np.frombuffer(body, dtype=np.dtype([("i", "<i4", 2), ("x", "<f8", 3), ("j", "<i4", 3)]))
            else:
                sc["skipped"].append(f"GRID record {key} of {nw} words")
                continue
            for r in a:
                sc["raw_grid"][int(r["i"][0])] = (int(r["i"][1]), r["x"].astype(float), int(r["j"][0]))
        elif key[0] in (2001, 2101, 2201) and nw % 13 == 0:
            for k in range(0, nw, 13):
                cid, typ, two, rid = struct.unpack_from("<4i", body, 4 * k)
                sc["cord2"][cid] = (_CORD_KIND.get(typ, "R"), rid,
                                    [float(x) for x in struct.unpack_from("<9f", body, 4 * k + 16)])
        elif key[0] in (1701, 1801, 1901) and nw % 6 == 0:
            for k in range(0, nw, 6):
                cid, typ, one, g1, g2, g3 = struct.unpack_from("<6i", body, 4 * k)
                sc["cord1"][cid] = (_CORD_KIND.get(typ, "R"), (g1, g2, g3))


def _geom2(recs, sc: dict):
    el = sc["elements"]
    for rec in recs:
        if len(rec) < 12:
            continue
        key = struct.unpack_from("<3i", rec)
        spec = _GEOM2.get(key)
        if spec is None:
            continue
        kind, w, off = spec
        a = np.frombuffer(rec[12:], "<i4")
        if a.size % w:
            continue
        a = a.reshape(-1, w)
        pid = a[:, 1].tolist()
        g = a[:, list(off)]
        if kind == "hexa":
            for f in _HEXA:
                el["quads"] += [tuple(r) for r in g[:, list(f)].tolist()]
                sc["pids"]["quads"] += pid
        elif kind == "penta":
            for f in ((0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)):
                el["quads"] += [tuple(r) for r in g[:, list(f)].tolist()]
                sc["pids"]["quads"] += pid
            for f in ((0, 1, 2), (3, 4, 5)):
                el["tris"] += [tuple(r) for r in g[:, list(f)].tolist()]
                sc["pids"]["tris"] += pid
        elif kind == "tetra":
            for f in ((0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)):
                el["tris"] += [tuple(r) for r in g[:, list(f)].tolist()]
                sc["pids"]["tris"] += pid
        else:
            el[kind] += [tuple(r) for r in g.tolist()]
            if kind in sc["pids"]:
                sc["pids"][kind] += pid


def _oug(name: str, recs, sc: dict):
    ident = None
    for rec in recs:
        if ident is None:
            if len(rec) < 40:
                continue
            w = struct.unpack_from("<10i", rec)
            (eig,) = struct.unpack_from("<f", rec, 20)
            ident = {"approach": w[0] // 10, "table": w[1] % 1000, "sort": w[1] // 1000, "subcase": w[3],
                     "mode": w[4], "eig": float(eig), "format": w[8], "wide": w[9]}
            continue
        idn, ident = ident, None
        if idn["table"] != 7 or idn["approach"] != 2:
            sc["other"][(name, idn["approach"], idn["table"])] = sc["other"].get((name, idn["approach"], idn["table"]), 0) + 1
            continue
        if idn["sort"] & 2:
            sc["sort2"] = True
            continue
        if idn["wide"] != 8 or idn["format"] != 1:
            sc["skipped"].append(f"{name} mode {idn['mode']}: {'complex' if idn['wide'] == 14 else 'unsupported'} "
                                 f"eigenvector data (format code {idn['format']}, {idn['wide']} words per point)")
            continue
        if len(rec) % 32:
            sc["skipped"].append(f"{name} mode {idn['mode']}: data record of {len(rec) // 4} words")
            continue
        a = np.frombuffer(rec, dtype=np.dtype([("k", "<i4"), ("t", "<i4"), ("v", "<f4", 6)]))
        a = a[a["t"] == 1]
        sc["modes"].append({"number": int(idn["mode"]), "eigenvalue": idn["eig"], "subcase": int(idn["subcase"]),
                            "ids": (a["k"] // 10).astype(int), "v": a["v"].astype(float), "table": name})


def _lama(recs, sc: dict):
    for k, rec in enumerate(recs):
        if k % 2 == 0 or len(rec) % 28:
            continue
        a = np.frombuffer(rec, dtype=np.dtype([("i", "<i4", 2), ("f", "<f4", 5)]))
        for r in a:
            sc["lama"][int(r["i"][0])] = [float(x) for x in r["f"]]         # eigenvalue, rad, cycles, gm, gk


def scan_op2(path: str) -> dict:
    """Parse the tables FLAAP uses.  Returns a dict with ``tables`` (names in file order), ``modes``,
    ``lama``, raw geometry, ``label`` and notes."""
    rd = _Reader(path)
    sc = {"tables": [], "modes": [], "lama": {}, "raw_grid": {}, "cord2": {}, "cord1": {},
          "elements": {"quads": [], "tris": [], "edges": []}, "pids": {"quads": [], "tris": []},
          "skipped": [], "other": {}, "sort2": False, "label": ""}
    sc["label"] = rd.header()
    for name, recs in rd.tables():
        sc["tables"].append(name)
        if name.startswith("GEOM1"):
            _geom1(recs, sc)
        elif name.startswith("GEOM2"):
            _geom2(recs, sc)
        elif name.startswith(_EIGVEC_TABLES):
            _oug(name, recs, sc)
        elif name == "LAMA":
            _lama(recs, sc)
        for _ in recs:                                    # exhaust (skip) what the parser did not consume
            pass
    if not sc["tables"]:
        raise ImportFormatError(f"{path}: no data blocks in the OP2 file")
    return sc


def _bulk_model(sc: dict, path: str) -> BulkModel:
    """BulkModel (basic GRIDs, CD, frames, elements) from the GEOM1 / GEOM2 content."""
    bm = BulkModel(frames={0: BASIC}, source=path, elements={k: v for k, v in sc["elements"].items() if v},
                   pids={k: v for k, v in sc["pids"].items() if v and len(v) == len(sc["elements"][k])})
    pending = dict(sc["raw_grid"])
    cord2, cord1 = dict(sc["cord2"]), dict(sc["cord1"])
    for g, (_, _, cd) in pending.items():
        if cd > 0:
            bm.cd[g] = cd
    progress = True
    while progress:
        progress = False
        for g in [g for g, (cp, _, _) in pending.items() if max(cp, 0) in bm.frames]:
            cp, xyz, _ = pending.pop(g)
            bm.grids[g] = bm.frames[max(cp, 0)].to_basic(xyz)
            progress = True
        for cid in [c for c, (_, rid, _) in cord2.items() if rid in bm.frames]:
            kind, rid, p = cord2.pop(cid)
            try:
                bm.frames[cid] = _frame3(kind, *(bm.frames[rid].to_basic(p[k:k + 3]) for k in (0, 3, 6)))
            except ValueError:
                continue
            progress = True
        for cid in [c for c, (_, gs) in cord1.items() if all(g in bm.grids for g in gs)]:
            kind, gs = cord1.pop(cid)
            try:
                bm.frames[cid] = _frame3(kind, *(bm.grids[g] for g in gs))
            except ValueError:
                continue
            progress = True
    bm.unresolved = {g: cp for g, (cp, _, _) in pending.items()}
    return bm


def _why_none(sc: dict, path: str) -> str:
    if sc["sort2"]:
        return (f"{path}: the eigenvectors are in SORT2 order; FLAAP reads SORT1 (DISPLACEMENT(SORT1, PLOT) = ALL). "
                + _HINT)
    if sc["skipped"]:
        return f"{path}: no real SORT1 eigenvectors ({'; '.join(sc['skipped'][:3])}). {_HINT}"
    oth = ", ".join(f"{n} (approach code {a}, table code {t})" for (n, a, t) in list(sc["other"])[:4])
    return (f"{path}: no eigenvector table (OUGV1 with approach code 2 = real eigenvalues, table code 7); data "
            f"blocks in the file: {', '.join(sc['tables'][:14])}{' ...' if len(sc['tables']) > 14 else ''}"
            + (f"; displacement-type tables found: {oth}" if oth else "")
            + ". Run SOL 103 with DISPLACEMENT(PLOT) = ALL and PARAM,POST,-1")


def _subcase_modes(sc: dict, subcase, say, path: str) -> list[dict]:
    modes = sc["modes"]
    subs = []
    for m in modes:
        if m["subcase"] not in subs:
            subs.append(m["subcase"])
    if subcase is not None and int(subcase) not in subs:
        raise ImportFormatError(f"{path}: no eigenvectors of subcase {subcase} (subcases in the file: {subs})")
    sel = int(subcase) if subcase is not None else subs[0]
    if subcase is None and len(subs) > 1:
        say(f"  nastran_op2: eigenvectors of subcases {subs}; subcase {sel} is read (key subcase picks another)")
    out, seen = [], set()
    for m in modes:
        if m["subcase"] == sel and m["number"] not in seen:
            seen.add(m["number"])
            out.append(m)
    out.sort(key=lambda m: m["number"])
    return out


def probe_op2(path: str) -> dict:
    """Cheap inventory for the preflight (native reader only)."""
    sc = scan_op2(path)
    modes = _subcase_modes(sc, None, lambda s: None, path) if sc["modes"] else []
    return {"tables": list(sc["tables"]), "label": sc["label"], "nmodes": len(modes),
            "freq_hz": [float(np.sqrt(abs(m["eigenvalue"])) / (2 * np.pi)) for m in modes],
            "ngrids": len(sc["raw_grid"]), "geometry": bool(sc["raw_grid"]), "lama": bool(sc["lama"]),
            "subcases": sorted({m["subcase"] for m in sc["modes"]}), "why": None if modes else _why_none(sc, path)}


def _native(op2, bulk, nmodes, frequency_file, modal_mass, rigid, skip_below_hz, subcase, say):
    tag = "nastran_op2"
    sc = scan_op2(op2)
    if not sc["modes"]:
        cls = _Unsupported if (sc["sort2"] or sc["skipped"]) else ImportFormatError
        raise cls(_why_none(sc, op2))
    for t in sc["skipped"][:4]:
        say(f"  {tag}: skipped {t}")
    modes = _subcase_modes(sc, subcase, say, op2)
    f = np.array([np.sqrt(abs(m["eigenvalue"])) / (2 * np.pi) for m in modes])
    neg = [m["number"] for m, x in zip(modes, f) if m["eigenvalue"] < 0 and x >= skip_below_hz]
    if neg:
        say(f"  {tag}: WARNING modes {neg} have negative eigenvalues above {skip_below_hz} Hz; they are read as "
            "elastic modes of frequency |f|")
    keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, tag)
    nrig = sum(1 for i in keep if f[i] < skip_below_hz)
    modes = [modes[i] for i in keep]
    f = f[keep]
    numbers = [m["number"] for m in modes]
    vecs = [dict(zip(m["ids"].tolist(), m["v"])) for m in modes]
    file_gm = None
    use_file = modal_mass is None or str(modal_mass).strip().lower() in ("file", "auto", "none")
    if sc["lama"] and use_file:
        file_gm = np.full(len(modes), np.nan)
        for k, (n, m) in enumerate(zip(numbers, modes)):
            row = sc["lama"].get(n)
            if row is not None and abs(row[0] - m["eigenvalue"]) <= 1e-4 * max(abs(m["eigenvalue"]), 1.0):
                file_gm[k] = row[3]
        say(f"  {tag}: generalized masses from the LAMA table")
    elif use_file:
        f06 = frequency_file or companion_f06(op2)
        if frequency_file and not os.path.isfile(frequency_file):
            raise ImportFormatError(f"frequency_file {frequency_file}: file not found")
        if f06:
            file_gm = f06_gen_mass(f06, numbers, 2 * np.pi * f, subcase, say, tag)
    gm = resolve_gen_mass(file_gm, modal_mass, len(modes), say, tag, modes=numbers)
    want = set().union(*(d.keys() for d in vecs))
    if sc["raw_grid"] and not bulk and want.intersection(sc["raw_grid"]):
        bm = _bulk_model(sc, op2)
        say(f"  {tag}: GRID coordinates from the GEOM1 table of the file ({len(bm.grids)} grids)")
    else:
        if not sc["raw_grid"]:
            say(f"  {tag}: the file has no geometry (GEOM1; PARAM,OGEOM,NO or POST,-2 without geometry)")
        bm = find_bulk(op2, want, bulk, say, tag)
    labels = [f"{'rigid' if k < nrig else 'mode'}{n}" for k, n in enumerate(numbers)]
    info = {"tables": list(sc["tables"]), "label": sc["label"], "backend": "native", "subcase": modes[0]["subcase"]}
    return bm, vecs, f, gm, labels, nrig, info


def _pynastran(op2, nmodes, modal_mass, rigid, skip_below_hz, subcase, say):
    """Optional backend (pyNastran): eigenvectors, eigenvalue table and geometry of the OP2.  Not exercised by
    FLAAP's tests when the package is not installed."""
    tag = "nastran_op2"
    try:
        from pyNastran.op2.op2_geom import read_op2_geom
    except Exception as exc:                                    # ImportError or a broken installation
        raise ImportFormatError(f"pyNastran is not available ({exc})") from None
    try:
        model = read_op2_geom(op2, debug=None)
        keys = sorted(model.eigenvectors, key=str)
        if not keys:
            raise ImportFormatError(f"{op2}: pyNastran found no real eigenvectors")
        key = keys[0]
        if subcase is not None:
            hit = [k for k in keys if (k if isinstance(k, int) else k[0]) == int(subcase)]
            if not hit:
                raise ImportFormatError(f"{op2}: no eigenvectors of subcase {subcase}")
            key = hit[0]
        ev = model.eigenvectors[key]
        data = np.asarray(ev.data, float)                       # (nmodes, npoints, 6)
        gids = np.asarray(ev.node_gridtype)[:, 0].astype(int)
        isg = np.asarray(ev.node_gridtype)[:, 1] == 1
        numbers = [int(x) for x in ev.modes]
        eig = np.asarray(getattr(ev, "eigns", getattr(ev, "eigrs", None)), float)
        f = np.sqrt(np.abs(eig)) / (2 * np.pi)
        keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, tag)
        nrig = sum(1 for i in keep if f[i] < skip_below_hz)
        file_gm = None
        for lam in getattr(model, "eigenvalues", {}).values():
            row = {int(m): float(g) for m, g in zip(lam.mode, lam.generalized_mass)}
            file_gm = np.array([row.get(numbers[i], np.nan) for i in keep])
            break
        gm = resolve_gen_mass(file_gm, modal_mass, len(keep), say, tag, modes=[numbers[i] for i in keep])
        bm = BulkModel(frames={0: BASIC}, source=op2)
        for cid, c in model.coords.items():
            if cid:
                bm.frames[int(cid)] = type(BASIC)(str(c.type)[-1].upper(), np.asarray(c.origin, float),
                                                 np.asarray(c.beta(), float))
        for nid, node in model.nodes.items():
            bm.grids[int(nid)] = np.asarray(node.get_position(), float)
            if node.cd:
                bm.cd[int(nid)] = int(node.cd if isinstance(node.cd, int) else node.Cd())
        vecs = [dict(zip(gids[isg].tolist(), data[i][isg])) for i in keep]
        labels = [f"{'rigid' if k < nrig else 'mode'}{numbers[i]}" for k, i in enumerate(keep)]
        return bm, vecs, f[keep], gm, labels, nrig, {"backend": "pynastran"}
    except ImportFormatError:
        raise
    except Exception as exc:
        raise ImportFormatError(f"{op2}: the pyNastran backend could not read the file "
                                f"({type(exc).__name__}: {exc})") from None


def read_op2_modal(op2: str, bulk: str | None = None, nmodes: int | None = None, *, frequency_file: str | None = None,
                   length_scale: float = 1.0, mass_scale: float = 1.0, transform=None, origin=(0.0, 0.0, 0.0),
                   modal_mass=None, rigid: bool = False, skip_below_hz: float = 1e-3, subcase: int | None = None,
                   backend: str = "auto", log=None) -> ModalModel:
    """Modal model from a Nastran OP2 (see the module docstring for the supported subset).

    ``backend``: ``"native"`` (FLAAP's reader), ``"pynastran"`` (optional package) or ``"auto"`` (native; a file
    outside its subset goes to pyNastran when that is installed).  Other arguments as
    :func:`flaap.io.nastran_pch.read_pch_modal`.
    """
    say = log if log is not None else (lambda s: None)
    backend = str(backend or "auto").lower()
    if backend not in ("auto", "native", "pynastran"):
        raise ImportFormatError(f"op2 backend {backend!r}: expected auto, native or pynastran")
    if backend == "pynastran":
        res = _pynastran(op2, nmodes, modal_mass, rigid, skip_below_hz, subcase, say)
    else:
        try:
            res = _native(op2, bulk, nmodes, frequency_file, modal_mass, rigid, skip_below_hz, subcase, say)
        except _Unsupported as exc:
            if backend == "native":
                raise
            try:
                res = _pynastran(op2, nmodes, modal_mass, rigid, skip_below_hz, subcase, say)
                say("  nastran_op2: read with the pyNastran backend (outside the native reader's subset)")
            except ImportFormatError as exc2:
                if "pyNastran is not available" in str(exc2):
                    raise exc from None
                raise
    bm, vecs, f, gm, labels, nrig, info = res
    mm = grid_modal(bm, vecs, f, gm, labels=labels, tag="nastran_op2", say=say, length_scale=length_scale,
                    mass_scale=mass_scale, transform=transform, origin=origin, rigid_count=nrig, name="nastran_op2")
    mm.info = info
    say(f"  nastran_op2: {os.path.basename(op2)}: {mm.nodes.shape[0]} grids, {len(vecs)} modes "
        f"({info.get('backend')} reader)")
    return mm


# ----------------------------------------------------------------------------------------------- writer
def write_op2(modal: ModalModel, path: str, elements: dict | None = None, *, units: str = "si", node_ids=None,
              geometry: bool = True, lama: bool = True, subcase: int = 1, label: str = "FLAAP") -> str:
    """Write ``modal`` (SI) as a 32-bit little-endian OP2 with the tables this module reads: ``GEOM1`` (GRID),
    ``GEOM2`` (CQUAD4 / CTRIA3 / CROD), ``LAMA`` and ``OUGV1`` (real SORT1 eigenvectors, single precision).

    The record structure follows solver-written ``PARAM,POST,-1`` files; it is meant for handing modes to
    FLAAP (and for the tests), not as a complete Nastran database.  ``units``: FLAAP unit-system name of the
    file; ``geometry=False`` / ``lama=False`` omit those tables (``PARAM,OGEOM,NO`` / old MSC versions).
    """
    from .modal_import import unit_scales
    ls, ms = unit_scales(units)
    nodes = np.asarray(modal.nodes, float) / ls
    sh = np.asarray(modal.shapes, float).copy()
    sh[:, :3] /= ls
    gm = np.asarray(modal.gen_mass, float) / (ms * ls ** 2)
    om = np.asarray(modal.omega, float)
    nn, _, nm = sh.shape
    ids = np.asarray(node_ids if node_ids is not None else
                     (modal.node_ids if modal.node_ids is not None else np.arange(1, nn + 1)), int)
    out = bytearray()

    def M(v):
        out.extend(struct.pack("<3i", 4, int(v), 4))

    def B(d: bytes):
        out.extend(struct.pack("<i", len(d)) + d + struct.pack("<i", len(d)))

    def table(name, sub, records, trailer=(101, 0, 0, 0, 0, 0, 0)):
        M(2)
        B(f"{name:<8.8s}".encode("ascii"))
        M(-1)
        M(7)
        B(struct.pack("<7i", *trailer))
        M(-2)
        M(1)
        M(0)
        M(len(sub) // 4)
        B(sub)
        it = -3
        for rec in records:
            M(it)
            M(1)
            M(0)
            M(len(rec) // 4)
            B(rec)
            it -= 1
        M(it)
        M(1)
        M(0)
        M(0)

    M(3)
    B(struct.pack("<3i", 1, 1, 26))
    M(7)
    B(_TAPE)
    M(2)
    B(f"{label:<8.8s}".encode("ascii"))
    M(-1)
    M(0)
    end = struct.pack("<3i", 65535, 65535, 65535)
    if geometry:
        g = bytearray(struct.pack("<3i", 4501, 45, 1))
        for nid, x in zip(ids, nodes):
            g += struct.pack("<2i3f3i", int(nid), 0, float(x[0]), float(x[1]), float(x[2]), 0, 0, 0)
        table("GEOM1", b"GEOM1   ", [bytes(g), end])
        el = elements if elements is not None else getattr(modal, "elements", None) or {}
        recs = []
        eid = 0
        for kind, key, w in (("edges", (3001, 30, 48), 4), ("quads", (2958, 51, 177), 14), ("tris", (5959, 59, 282), 13)):
            if not len(el.get(kind, [])):
                continue
            r = bytearray(struct.pack("<3i", *key))
            for e in el[kind]:
                eid += 1
                row = [eid, 1] + [int(ids[int(i)]) for i in e]
                r += struct.pack(f"<{w}i", *(row + [0] * (w - len(row))))
            recs.append(bytes(r))
        if recs:
            table("GEOM2", b"GEOM2   ", recs + [end], trailer=(102, 0, 0, 0, 0, 0, 0))
    text = (f"{'FLAAP modes':<128.128s}" + f"{'written by flaap.io.nastran_op2.write_op2':<128.128s}"
            + f"{'':<128s}").encode("ascii")
    if lama:
        ident = bytearray(struct.pack("<50i", 21, 6, *([0] * 7), 7, *([0] * 40))) + text
        rows = b"".join(struct.pack("<2i5f", m + 1, m + 1, om[m] ** 2, om[m], om[m] / (2 * np.pi), gm[m],
                                    gm[m] * om[m] ** 2) for m in range(nm))
        table("LAMA", b"LAMA    ", [bytes(ident), rows], trailer=(101, nm, 0, 0, 0, 0, 0))
    recs = []
    for m in range(nm):
        ident = bytearray(struct.pack("<5if4i40i", 23, 7, 0, int(subcase), m + 1, float(om[m] ** 2), 0, 0, 1, 8,
                                      *([0] * 40))) + text
        d = np.zeros(nn, dtype=np.dtype([("k", "<i4"), ("t", "<i4"), ("v", "<f4", 6)]))
        d["k"] = ids * 10 + 3
        d["t"] = 1
        d["v"] = sh[:, :, m]
        recs += [bytes(ident), d.tobytes()]
    table("OUGV1", b"OUG1    " + struct.pack("<5i", 1, 1, 26, 0, 1), recs, trailer=(101, 0, nn * 8, 0, 0, 0, 1))
    M(0)
    with open(path, "wb") as fh:
        fh.write(bytes(out))
    return str(path)
