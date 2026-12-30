"""Generalized-aerodynamic-force databases: save / reuse GAF tables, Nastran QHH import, on-disk AIC cache.

GAF file (``gaf_save`` / ``gaf_file``)
--------------------------------------
Text (any suffix but ``.npz``), the output-contract grammar (:mod:`flaap.io.results_txt`)::

    kind            gaf_table
    format          flaap-gaf 1
    nsets           1
    set1.mach       0.901
    set1.bref       0.2794            # reference semi-chord b of k = w b / V
    set1.nmodes     4
    set1.names      mode 1, mode 2, mode 3, mode 4
    set1.k_list     0.0001, 0.03, ...
    set1.symmetry   symmetric
    set1.method     dlm
    set1.mesh_hash  3f2a...           # aero boxes + symmetry (16 hex digits of SHA-256)
    set1.modes_hash 9c1d...           # mode shapes on the boxes (h, dh/dx, h at the force points)
    set1.freq_hz    9.6, 38.2, ...    # structural frequencies of the modes (none if unknown)
    set1.gust       true

    table Q.1                         # one row per (k, row, column); full double precision (repr)
      ik  row  col  re  im
    end
    table Qg.1                        # gust column (when set1.gust is true)
      ik  row  re  im
    end

``.npz``: the same keys (``set1_Q`` complex (nk, nm, nm), ``set1_Qg``, ...) and ``meta`` (JSON).  Both
round-trip bit-identically.

Panel pressures (dCp per mode and of the gust, on the wing boxes and the body panels) are what gust loads are
integrated from.  They are stored when the run has them: in the ``.npz`` itself, or beside a text file in
``<name>_pressures.npz``.  Every set of pressures carries a hash of the table it belongs to (:func:`pressure_key`);
pressures of another table are left out (``meta["pressures_note"]`` says so) and the matrices are still read.
  ``Q`` is the GAF of FLAAP (``Q = H_f^T diag(area) dCp``, force / dynamic
pressure on the modelled half, harmonic ``exp(i w t)``).

Nastran QHH (``qhh_file``)
--------------------------
OUTPUT4, unformatted (binary: dense, sparse and BIGMAT, either byte order, :func:`read_op4_binary`) or formatted
(dense, :mod:`flaap.io.op4`).  Either one matrix per k (names ``QHH001`` ... / ``Q0000001`` ... in k order, as
``export op4`` of FLAAP writes them, with optional ``QHG001`` ... gust columns) or a single complex matrix
``QHHL`` (or ``QHH``) of ``nm`` rows and ``nm x nk`` columns taken as ``nk`` consecutive blocks of ``nm``
columns in ``qhh_k_list`` order.

What was checked, and against what:

* The OUTPUT4 record layout (header NCOL / NROW / FORM / TYPE / name, column records ICOL / IROW / NW, complex
  values real-imaginary interleaved, sparse strings, BIGMAT, closing column NCOL + 1) follows the NASTRAN-95
  DMAP manual (OUTPUT4) and pyNastran's reader; the binary reader reproduces, value for value, the formatted
  twins of the dense / sparse / BIGMAT binary files that Nastran wrote for pyNastran's test suite (real and
  complex, single and double precision).
* The QHH semantics are *not* verified against a Nastran-written QHH with known values: the per-k names and
  the QHH(L) block order are those of FLAAP's own export (``export op4``), against which the import is tested
  bit-identically.  A public MSC-written ``QHHL`` (one SOL 145 DMAP alter) is ``nm x nm*N`` complex, which fits
  the block reading; community notes give one block per (Mach, k) pair in MKAERO1 order (each Mach with its k
  list) - give ``qhh_k_list`` in that order for one Mach (``qhh_mach``).
* Normalisation: Nastran's Q_hh is per unit dynamic pressure with k = omega b / V, b the reference semichord
  (MSC Aeroelastic User's Guide, eqs. 2-1 ... 2-4 and the PK equation 2-128), as FLAAP's GAF; set ``bref``
  to REFC / 2 of the AERO / AEROS card.  Signs and the half / full-model convention follow the Nastran model
  (symmetric half model: Q of the half): check one k against a FLAAP table of the same planform.
"""
from __future__ import annotations

import hashlib
import json
import re
import zipfile
from pathlib import Path

import numpy as np

FORMAT = "flaap-gaf 1"


# ----------------------------------------------------------------- hashes
def _qhash(h, a, digits: int = 9):
    """Feed array ``a`` to ``h`` rounded to ``digits`` significant digits of its largest entry (the hash then
    survives last-bit differences of a BLAS)."""
    a = np.asarray(a)
    if a.dtype.kind == "c":
        _qhash(h, a.real, digits)
        _qhash(h, a.imag, digits)
        return
    a = np.asarray(a, float)
    h.update(str(a.shape).encode())
    s = float(np.max(np.abs(a))) if a.size else 0.0
    if s > 0 and np.isfinite(s):
        q = np.round(a / s * 10.0 ** digits).astype(np.int64)
        h.update(repr(float(f"{s:.{digits}e}")).encode())
        h.update(q.tobytes())


def mesh_hash(mesh) -> str:
    h = hashlib.sha256(b"mesh")
    _qhash(h, mesh.corners)
    h.update(str(getattr(mesh, "symmetry", "none")).encode())
    if getattr(mesh, "ground_z", None) is not None:
        h.update(f"ground {float(mesh.ground_z)!r}".encode())
    for name in ("colloc", "gamma", "panel_control", "jig_slope"):
        a = getattr(mesh, name, None)
        if a is not None:
            h.update(name.encode())
            _qhash(h, a)
    for name in sorted(getattr(mesh, "control", {}) or {}):
        h.update(name.encode())
        _qhash(h, np.nan_to_num(np.asarray(mesh.control[name], float), nan=-1e30))
    return h.hexdigest()[:16]


def modes_hash(modes) -> str:
    h = hashlib.sha256(b"modes")
    for a in (modes.h_c, modes.hx_c, modes.h_f):
        _qhash(h, a)
    h.update("|".join(map(str, modes.names)).encode())
    return h.hexdigest()[:16]


def bytes_hash(*items) -> str:
    h = hashlib.sha256()
    for it in items:
        if isinstance(it, (bytes, bytearray)):
            h.update(it)
        elif isinstance(it, np.ndarray):
            _qhash(h, it)
        else:
            h.update(json.dumps(it, sort_keys=True, default=str).encode())
    return h.hexdigest()[:20]


# ----------------------------------------------------------------- GAF file
def table_meta(tab, mesh=None, modes=None, method="dlm", freq_hz=None, section_hash=None) -> dict:
    """Meta data stored with a table.  ``section_hash`` (``aero.sections.section_hash``; TSD with ``tsd_sections`` or
    section files) is stored only when given, so that tables of every other case keep their meta unchanged."""
    meta = {"mach": float(tab.mach), "bref": float(tab.bref), "nmodes": int(np.asarray(tab.Q).shape[1]),
            "names": [str(n) for n in tab.names], "k_list": [float(k) for k in tab.k],
            "symmetry": str(getattr(mesh, "symmetry", "none")) if mesh is not None else None,
            "method": str(method),
            "mesh_hash": mesh_hash(mesh) if mesh is not None else None,
            "modes_hash": modes_hash(modes) if modes is not None else None,
            "freq_hz": None if freq_hz is None else [float(f) for f in np.atleast_1d(freq_hz)],
            "gust": tab.Qg is not None}
    if section_hash is not None:
        meta["section_hash"] = str(section_hash)
    return meta


def pressure_file(path) -> Path:
    """The file with the panel pressures that stands beside the text GAF file ``path``."""
    p = Path(path)
    return p.with_name(p.stem + "_pressures.npz")


def pressure_key(tab) -> str:
    """Hash of the matrices the pressures of a table belong to."""
    return bytes_hash([float(tab.mach), float(tab.bref)], np.asarray(tab.k, float), np.asarray(tab.Q, complex),
                      np.zeros(0) if tab.Qg is None else np.asarray(tab.Qg, complex))


def _pressures(sets) -> dict:
    """Arrays ``set<i>_cp`` / ``_cpg`` (wing boxes), ``_body_cp`` / ``_body_cpg`` (body panels) and ``_key``."""
    arrs = {}
    for i, (tab, _m) in enumerate(sets, 1):
        if tab.cp is None:
            continue
        body = getattr(tab, "zona6_bodies", None) or {}
        found = {"cp": tab.cp, "cpg": tab.cpg, "body_cp": body.get("cp"), "body_cpg": body.get("cpg")}
        arrs.update({f"set{i}_{n}": np.asarray(a) for n, a in found.items() if a is not None})
        arrs[f"set{i}_key"] = np.array(pressure_key(tab))
    return arrs


def _attach_pressures(sets, d, where: str):
    """Give the tables of ``sets`` their pressures from the arrays ``d`` (those with the key of the table)."""
    have = {str(d[n]): n[:-3] for n in d if n.startswith("set") and n.endswith("_key")}
    for tab, meta in sets:
        pre = have.get(pressure_key(tab))
        if pre is None:
            if have:
                meta["pressures_note"] = f"the pressures in {where} belong to another table"
            continue
        get = lambda n: d.get(f"{pre}{n}")                                    # noqa: E731
        cp, cpg, nk = get("cp"), get("cpg"), len(tab.k)
        ok = cp is not None and cp.ndim == 3 and cp.shape[0] == nk and cp.shape[2] == len(tab.names)
        ok = ok and (cpg is None or cpg.shape == cp.shape[:2])
        if not ok or not all(np.isfinite(a).all() for a in (cp, cpg) if a is not None):
            meta["pressures_note"] = f"the pressures in {where} are damaged"
            continue
        tab.cp, tab.cpg = cp, cpg
        if get("body_cp") is not None:
            tab.stored_body_cp = (get("body_cp"), get("body_cpg"))


def save_gaf(path, sets: list) -> Path:
    """Write ``sets`` = [(GAFTable, meta dict)] (one per Mach number) to ``path`` (.npz or text), with the panel
    pressures of the tables that have them (text: in :func:`pressure_file`)."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    press = _pressures(sets)
    if p.suffix.lower() == ".npz":
        arrs = {}
        for i, (tab, _m) in enumerate(sets, 1):
            arrs[f"set{i}_k"] = np.asarray(tab.k, float)
            arrs[f"set{i}_Q"] = np.asarray(tab.Q, complex)
            if tab.Qg is not None:
                arrs[f"set{i}_Qg"] = np.asarray(tab.Qg, complex)
        meta = {"format": FORMAT, "nsets": len(sets), "sets": [m for _t, m in sets]}
        with open(p, "wb") as f:
            np.savez(f, meta=np.array(json.dumps(meta)), **arrs, **press)
        return p
    from ..io.results_txt import TxtDoc
    doc = TxtDoc("gaf_table", "generalized aerodynamic forces Q(k) per Mach number", p.name)
    doc.kv("format", FORMAT)
    doc.kv("nsets", len(sets))
    for i, (tab, m) in enumerate(sets, 1):
        for key in ("mach", "bref", "nmodes", "names", "k_list", "symmetry", "method", "mesh_hash", "modes_hash",
                    "freq_hz", "gust") + (("section_hash",) if m.get("section_hash") else ()):
            doc.tree([f"set{i}", key], m.get(key))
    for i, (tab, _m) in enumerate(sets, 1):
        Q = np.asarray(tab.Q, complex)
        nk, nm, _ = Q.shape
        ik, r, c = np.meshgrid(np.arange(nk), np.arange(nm), np.arange(nm), indexing="ij")
        doc.table(f"Q.{i}", {"ik": ik.ravel() + 1, "row": r.ravel() + 1, "col": c.ravel() + 1,
                             "re": Q.real.ravel(), "im": Q.imag.ravel()}, sig=None)
        if tab.Qg is not None:
            G = np.asarray(tab.Qg, complex)
            ik, r = np.meshgrid(np.arange(nk), np.arange(nm), indexing="ij")
            doc.table(f"Qg.{i}", {"ik": ik.ravel() + 1, "row": r.ravel() + 1, "re": G.real.ravel(),
                                  "im": G.imag.ravel()}, sig=None)
    doc.write(p)
    if press:
        with open(pressure_file(p), "wb") as f:
            np.savez(f, **press)
    return p


def save_table_npz(path, tab, method=None, *, metadata=None) -> Path:
    """The ``gaf_table.npz`` of a flutter run: the arrays of ``GAFTable.save`` plus the aero method that computed
    them (``method``), so that :func:`load_gaf` can compare it with the config that reuses the table."""
    p = Path(path)
    arrs = dict(k=tab.k, Q=tab.Q, Qg=tab.Qg if tab.Qg is not None else np.zeros(0), mach=tab.mach, bref=tab.bref,
                names=np.array(tab.names))
    if metadata is not None:
        arrs["provenance"] = np.array(json.dumps(metadata))
    if method is not None:
        arrs["method"] = np.array(str(method))
    with open(p, "wb") as f:
        np.savez(f, **arrs)
    return p


def _listv(x):
    if x is None or x == "none":
        return None
    return list(x) if isinstance(x, list) else [x]


def _dense_rows(table, shape, name):
    """The text format is dense. Never silently fill holes or overwrite a repeated coordinate."""
    from ..io.results_txt import _col
    import math
    fields = ("ik", "row", "col")[:len(shape)]
    indices = []
    count = math.prod(shape)
    for key, size in zip(fields, shape):
        x = np.asarray(_col(table, key), float)
        if x.shape != (count,) or not np.all(np.isfinite(x) & (x == np.floor(x)) & (x >= 1) & (x <= size)):
            raise ValueError(f"{name}: expected {count} rows with integer {key} in 1..{size}")
        indices.append(x.astype(np.intp) - 1)
    if np.unique(np.ravel_multi_index(tuple(indices), shape)).size != count:
        raise ValueError(f"{name}: duplicate coordinate or missing entry")
    data = np.empty(shape, complex)
    for key, part in (("re", data.real), ("im", data.imag)):
        x = np.asarray(_col(table, key), float)
        if x.shape != (count,) or not np.isfinite(x).all():
            raise ValueError(f"{name}: invalid {key} column")
        part[tuple(indices)] = x
    return data


def validate_table(tab, meta, source):
    k = np.asarray(tab.k)
    n = len(tab.names)
    if (not n or k.ndim != 1 or not k.size or np.iscomplexobj(k) or not np.isfinite(k).all()
            or k[0] < 0 or np.any(np.diff(k) <= 0) or not np.isfinite(tab.mach) or tab.mach < 0
            or not np.isfinite(tab.bref) or tab.bref <= 0):
        raise ValueError(f"{source}: invalid modes, k grid, Mach or reference length")
    if (tab.Q.shape != (k.size, n, n) or not np.isfinite(tab.Q).all()
            or (tab.Qg is not None and (tab.Qg.shape != (k.size, n) or not np.isfinite(tab.Qg).all()))):
        raise ValueError(f"{source}: invalid Q/Qg shape or non-finite coefficients")
    if (meta.get("nmodes", n) != n or meta.get("gust", tab.Qg is not None) is not (tab.Qg is not None)
            or list(meta.get("names", tab.names)) != list(tab.names)
            or not np.array_equal(meta.get("k_list", k), k)
            or meta.get("mach", tab.mach) != tab.mach or meta.get("bref", tab.bref) != tab.bref):
        raise ValueError(f"{source}: metadata does not match GAF arrays")


def load_gaf(path) -> list:
    try:
        sets = _read_sets(path)
        if not sets or len({t.mach for t, _ in sets}) != len(sets):
            raise ValueError("empty file or duplicate Mach")
        for tab, meta in sets:
            validate_table(tab, meta, path)
            tab.sectional = str(meta.get("method")) == "strip"        # see GAFTable.sectional
        return sets
    except (KeyError, TypeError, IndexError, OverflowError, ValueError) as exc:
        raise ValueError(f"gaf_file {path}: {exc}") from exc


def _read_sets(path) -> list:
    """Read a GAF file -> [(GAFTable, meta)]."""
    from .gaf import GAFTable
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"gaf_file {p} not found")
    out = []
    if p.suffix.lower() == ".npz":
        with np.load(p, allow_pickle=False) as archive:
            d = {key: archive[key] for key in archive.files}
        if "meta" not in d and "Q" not in d and any(n.endswith("_key") for n in d):
            raise ValueError("these are only the panel pressures of a table; give the table file beside it")
        if "meta" not in d:                          # GAFTable.save / save_table_npz (route flutter's gaf_table.npz)
            Qg = d["Qg"] if d["Qg"].size else None
            tab = GAFTable(d["k"], d["Q"], Qg, float(d["mach"]), float(d["bref"]), [str(n) for n in d["names"]])
            m = table_meta(tab)
            # the aero method is stored by save_table_npz; an older file does not say (no 'computed with' warning)
            m["method"] = str(d["method"]) if "method" in d else None
            if "provenance" in d:
                m.update(json.loads(str(d["provenance"])))
            return [(tab, m)]
        meta = json.loads(str(d["meta"]))
        for i, m in enumerate(meta["sets"], 1):
            Qg = d[f"set{i}_Qg"] if f"set{i}_Qg" in d else None
            out.append((GAFTable(d[f"set{i}_k"], d[f"set{i}_Q"], Qg, float(m["mach"]), float(m["bref"]),
                                 list(m["names"]), sectional=m.get("method") == "strip"), m))
        _attach_pressures(out, d, p.name)
        return out
    from ..io.results_txt import check_rows, read_txt
    t = read_txt(p)
    v, tabs = t["values"], t["tables"]
    if v.get("kind") != "gaf_table":
        raise ValueError(f"gaf_file {p}: not a FLAAP GAF file (kind {v.get('kind')!r}, expected gaf_table)")
    check_rows(f"gaf_file {p}", tabs)
    for i in range(1, int(v.get("nsets", 1)) + 1):
        s = v.get(f"set{i}")
        if not isinstance(s, dict):
            raise ValueError(f"gaf_file {p}: set{i} missing")
        m = {key: s.get(key) for key in ("mach", "bref", "nmodes", "symmetry", "method", "mesh_hash", "modes_hash",
                                         "gust")}
        if s.get("section_hash") not in (None, "none", ""):
            m["section_hash"] = str(s["section_hash"])
        m["names"] = [str(x) for x in _listv(s.get("names"))]
        m["k_list"] = [float(x) for x in _listv(s.get("k_list"))]
        fr = _listv(s.get("freq_hz"))
        m["freq_hz"] = None if fr is None else [float(x) for x in fr]
        for key in ("mesh_hash", "modes_hash", "symmetry"):
            if m[key] in ("none", ""):
                m[key] = None
        nk, nm = len(m["k_list"]), int(m["nmodes"])
        tq = tabs.get(f"Q.{i}")
        if tq is None:
            raise ValueError(f"gaf_file {p}: table Q.{i} missing")
        if float(m["nmodes"]) != nm or nm <= 0 or nk <= 0:
            raise ValueError("invalid GAF dimensions")
        Q = _dense_rows(tq, (nk, nm, nm), f"Q.{i}")
        tg = tabs.get(f"Qg.{i}")
        if m["gust"] is not (tg is not None):
            raise ValueError(f"Qg.{i}: gust flag and table disagree")
        Qg = None if tg is None else _dense_rows(tg, (nk, nm), f"Qg.{i}")
        out.append((GAFTable(np.asarray(m["k_list"], float), Q, Qg, float(m["mach"]), float(m["bref"]),
                             m["names"]), m))
    side = pressure_file(p)
    if side.is_file():
        try:
            with np.load(side, allow_pickle=False) as archive:
                d = {key: archive[key] for key in archive.files}
        except (OSError, ValueError, EOFError, zipfile.BadZipFile):       # the matrices do not depend on it
            for _t, m in out:
                m["pressures_note"] = f"{side.name} cannot be read"
        else:
            _attach_pressures(out, d, side.name)
    return out


def select_set(sets: list, mach: float, what: str):
    for tab, m in sets:
        if abs(float(tab.mach) - mach) <= 1e-9:
            return tab, m
    raise ValueError(f"{what}: no GAF table at mach {mach:g} (the file has mach "
                     f"{', '.join(f'{float(t.mach):g}' for t, _ in sets)}); compute it with gaf_save at this Mach")


def check_table(tab, meta: dict, *, nm: int, bref: float, mach: float, k_list=None, mesh=None, modes=None,
                freq_hz=None, symmetry=None, what="gaf_file", section_hash=None) -> list:
    """Consistency of a stored table with the case.  Raises ValueError for a mismatch that makes the GAFs
    wrong (mode count, bref, Mach, k list, aero mesh, mode shapes, symmetry); returns warning strings."""
    warns = []
    Q = np.asarray(tab.Q)
    if Q.shape[1] != nm:
        raise ValueError(f"{what}: {Q.shape[1]} modes in the stored GAFs, the case has {nm} (nmodes / control "
                         "columns must match the run that wrote the file)")
    if abs(float(tab.bref) - bref) > 1e-9 * max(abs(bref), 1.0):
        raise ValueError(f"{what}: stored bref {float(tab.bref):g}, the case has bref {bref:g}; k = w b / V "
                         "depends on it - give the same bref")
    if abs(float(tab.mach) - mach) > 1e-9:
        raise ValueError(f"{what}: stored mach {float(tab.mach):g}, the case has mach {mach:g}")
    if k_list is not None:
        kk = np.asarray(k_list, float)
        if kk.size != tab.k.size or not np.allclose(kk, tab.k, rtol=1e-9, atol=1e-12):
            raise ValueError(f"{what}: stored k list ({tab.k.size} values {float(tab.k[0]):g} ... "
                             f"{float(tab.k[-1]):g}) differs from the case's ({kk.size} values {float(kk[0]):g} ... "
                             f"{float(kk[-1]):g}); remove k_list / kmax / nk to use the stored list")
    if (meta.get("section_hash") or None) != (section_hash or None):
        raise ValueError(f"{what}: the conditions of the method (bodies and body method; piston or TSD section, incidence, geometry, grid or solver settings) differ from those the GAFs were computed with (stored "
                         f"{meta.get('section_hash') or 'none: thickness / camber names only'}, the case has "
                         f"{section_hash or 'none: thickness / camber names only'}); recompute with gaf_save")
    if symmetry is not None and meta.get("symmetry") not in (None, symmetry):
        raise ValueError(f"{what}: stored symmetry {meta.get('symmetry')}, the case has {symmetry}")
    if mesh is not None and meta.get("mesh_hash") and meta["mesh_hash"] != mesh_hash(mesh):
        raise ValueError(f"{what}: the aero mesh differs from the one the GAFs were computed on (mesh hash "
                         f"{meta['mesh_hash']} vs {mesh_hash(mesh)}); recompute with gaf_save")
    if modes is not None and meta.get("modes_hash") and meta["modes_hash"] != modes_hash(modes):
        raise ValueError(f"{what}: the mode shapes on the aero boxes differ from the stored ones (modes hash "
                         f"{meta['modes_hash']} vs {modes_hash(modes)}): the structure, the spline or nmodes "
                         "changed; recompute with gaf_save")
    if freq_hz is not None and meta.get("freq_hz") is not None:
        a, b = np.asarray(meta["freq_hz"], float), np.asarray(freq_hz, float)
        if a.shape != b.shape or not np.allclose(a, b, rtol=1e-6):
            warns.append(f"{what}: the structural frequencies differ from those stored with the GAFs "
                         f"(stored {', '.join(f'{x:.4g}' for x in a)} Hz)")
    if [str(n) for n in tab.names] != [str(n) for n in (modes.names if modes is not None else tab.names)]:
        warns.append(f"{what}: mode names differ from the stored ones")
    return warns


# ----------------------------------------------------------------- Nastran QHH (OP4)
_OP4_WORDS = {1: (1, "f", False), 2: (2, "d", False), 3: (2, "f", True), 4: (4, "d", True)}   # words per value


def is_binary_op4(path) -> bool:
    """True when the file starts with a Fortran record marker of 24 (or 48, 64-bit integers) bytes in either
    byte order, i.e. an unformatted OUTPUT4 header record."""
    with open(path, "rb") as f:
        b = f.read(4)
    return len(b) == 4 and any(int.from_bytes(b, e, signed=True) in (24, 48) for e in ("little", "big"))


def read_op4_binary(path) -> dict:
    """``{name: array}`` of an unformatted (binary) OUTPUT4 file: dense, sparse (string records) and BIGMAT.

    Layout as read by pyNastran's ``op4.py`` (``_determine_endian``, ``_read_matrix_binary``,
    ``get_markers_sparse``) and described for OUTPUT4 in the NASTRAN-95 DMAP manual (um/DMAP.TXT):
    Fortran sequential records ``[n] payload [n]``; header record ``NCOL, NROW, FORM, TYPE`` (int32) + 8-character
    name (24 bytes; 48 bytes with 64-bit integers and a 16-character name); the byte order is the one in which
    the first marker reads 24 (or 48).  Column records start with ``ICOL, IROW, NW`` (NW in 4-byte words; TYPE 1
    real single = 1 word per value, 2 real double = 2, 3 complex single = 2, 4 complex double = 4; complex
    values are real, imaginary interleaved).  ``IROW = 0``: sparse column of strings, each with the header
    ``IS`` (``L = IS // 65536 - 1`` words from row ``IS - 65536 (L + 1)``) or, for BIGMAT (negative NROW), the
    two words ``L + 1, IROW``.  The matrix ends with the column ``NCOL + 1``.  Verified against the binary /
    formatted twins written by Nastran for pyNastran's tests (dense, sparse, BIGMAT; real / complex, single /
    double)."""
    import struct
    data = Path(path).read_bytes()
    first = data[:4]
    end = next((e for e, c in (("<", "little"), (">", "big")) if int.from_bytes(first, c, signed=True) in (24, 48)),
               None)
    if end is None:
        raise ValueError(f"{path}: not an unformatted OUTPUT4 file (the first record marker is not 24 or 48)")
    wide = struct.unpack(end + "i", first)[0] == 48
    pos = 0
    out: dict = {}

    def record():
        nonlocal pos
        if pos + 4 > len(data):
            return None
        (n,) = struct.unpack_from(end + "i", data, pos)
        if n < 0 or pos + 8 + n > len(data):
            raise ValueError(f"{path}: broken record marker at byte {pos}")
        body = data[pos + 4:pos + 4 + n]
        (n2,) = struct.unpack_from(end + "i", data, pos + 4 + n)
        if n2 != n:
            raise ValueError(f"{path}: record markers {n} / {n2} differ at byte {pos}")
        pos += 8 + n
        return body

    iw = "q" if wide else "i"
    isz = 8 if wide else 4
    while True:
        head = record()
        if head is None or not head.strip(b"\x00"):
            break
        ncol, nrow, form, typ = struct.unpack_from(end + "4" + iw, head, 0)
        name = head[4 * isz:].decode("ascii", "replace").strip().strip("\x00").strip()
        if typ not in _OP4_WORDS:
            raise ValueError(f"{path}: matrix {name}: unknown type {typ}")
        wpv, fmt, cplx = _OP4_WORDS[typ]
        big = nrow < 0 or abs(nrow) > 65535
        nrow = abs(nrow)
        a = np.zeros((nrow, ncol), np.complex128 if cplx else np.float64)
        bpv = 4 * wpv
        while True:
            rec = record()
            if rec is None:
                raise ValueError(f"{path}: matrix {name}: end of file before the closing column")
            icol, irow, nw = struct.unpack_from(end + "3" + iw, rec, 0)
            body = rec[3 * isz:]
            if len(body) < 4 * nw and len(rec) == 3 * isz:          # values in a record of their own
                body = record() or b""
            if icol > ncol:
                break
            if not 1 <= icol <= ncol:
                raise ValueError(f"{path}: matrix {name}: column {icol} outside 1 ... {ncol}")

            def put(row, raw):
                n = len(raw) // bpv
                v = np.asarray(struct.unpack(end + f"{n * (2 if cplx else 1)}{fmt}", raw[:n * bpv]), float)
                if cplx:
                    v = v[0::2] + 1j * v[1::2]
                if row < 1 or row - 1 + v.size > nrow:
                    raise ValueError(f"{path}: matrix {name}: column {icol} rows {row} ... {row - 1 + v.size} "
                                     f"outside 1 ... {nrow}")
                a[row - 1:row - 1 + v.size, icol - 1] = v

            if irow != 0:
                put(irow, body[:4 * nw])
                continue
            p, stop = 0, 4 * nw
            while p < stop:
                if big:
                    l1, r = struct.unpack_from(end + "2i", body, p)
                    L = l1 - 1
                    p += 8
                else:
                    (IS,) = struct.unpack_from(end + "i", body, p)
                    L = IS // 65536 - 1
                    r = IS - 65536 * (L + 1)
                    p += 4
                if L <= 0:
                    break
                put(r, body[p:p + 4 * L])
                p += 4 * L
        out[name] = a
    if not out:
        raise ValueError(f"{path}: no matrix found")
    return out


def read_op4_any(path) -> dict:
    """``{name: array}`` of an OUTPUT4 file, binary (:func:`read_op4_binary`) or formatted
    (:func:`flaap.io.op4.read_op4`, dense)."""
    if is_binary_op4(path):
        return read_op4_binary(path)
    from ..io.op4 import read_op4
    return read_op4(path)


_QHH = re.compile(r"^(QHH(\d{3,})|Q(\d{7}))$")
_QHG = re.compile(r"^(QHG(\d{3,})|G(\d{7}))$")


def read_qhh_op4(path, k_list, mach: float, bref: float, names=None, nm: int | None = None):
    """GAF table from an OUTPUT4 file, binary or formatted (see the module docstring)."""
    from .gaf import GAFTable
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"qhh_file {p} not found")
    try:
        mats = read_op4_any(p)
    except NotImplementedError as exc:
        raise ValueError(f"qhh_file {p}: {exc} (formatted OUTPUT4 is read dense only; write the matrices "
                         "unformatted (binary, also sparse) or formatted dense)") from exc
    k = np.asarray(k_list, float)
    per = sorted(((int(m.group(2) or m.group(3)), n) for n in mats if (m := _QHH.match(n.upper()))))
    gus = sorted(((int(m.group(2) or m.group(3)), n) for n in mats if (m := _QHG.match(n.upper()))))
    if per:
        if len(per) != k.size:
            raise ValueError(f"qhh_file {p}: {len(per)} QHH matrices, qhh_k_list has {k.size} values")
        Q = np.stack([np.asarray(mats[n], complex) for _, n in per])
    elif {"QHH", "QHHL"} & {n.upper() for n in mats}:
        nm_ = "QHHL" if "QHHL" in {n.upper() for n in mats} else "QHH"
        A = np.asarray(next(mats[n] for n in mats if n.upper() == nm_), complex)
        r = A.shape[0]
        if A.shape[1] != r * k.size:
            raise ValueError(f"qhh_file {p}: {nm_} is {A.shape[0]} x {A.shape[1]}; with {k.size} k values it "
                             f"must be {r} x {r * k.size} (k blocks of {r} columns)")
        Q = np.stack([A[:, i * r:(i + 1) * r] for i in range(k.size)])
    else:
        raise ValueError(f"qhh_file {p}: no QHH matrix (names QHH001 ..., QHHL or QHH); found {', '.join(mats)}")
    if Q.shape[1] != Q.shape[2]:
        raise ValueError(f"qhh_file {p}: QHH must be square, got {Q.shape[1]} x {Q.shape[2]}")
    if nm is not None and Q.shape[1] != nm:
        raise ValueError(f"qhh_file {p}: QHH has {Q.shape[1]} modes, the case has {nm} (nmodes must match the "
                         "modal set of the run that wrote QHH)")
    Qg = None
    if gus:
        if len(gus) != k.size:
            raise ValueError(f"qhh_file {p}: {len(gus)} QHG matrices, qhh_k_list has {k.size} values")
        Qg = np.stack([np.asarray(mats[n], complex).reshape(-1) for _, n in gus])
    if np.any(np.diff(k) <= 0):
        raise ValueError("qhh_k_list must be strictly increasing")
    names = list(names) if names is not None else [f"mode {i + 1}" for i in range(Q.shape[1])]
    return GAFTable(k, Q, Qg, float(mach), float(bref), names[:Q.shape[1]])


# ----------------------------------------------------------------- on-disk caches
class DiskAIC:
    """``k -> D(k)`` of the DLM with an on-disk cache: ``<dir>/aic_<key>_<k>.npy`` where ``key`` hashes the
    aero mesh, symmetry, Mach, bref and the DLM version.  A miss builds the DLM (lazily) and stores D."""

    VERSION = "dlm-1"

    def __init__(self, mesh, mach: float, bref: float, cache_dir, log=print):
        self.mesh, self.mach, self.bref = mesh, float(mach), float(bref)
        self.dir = Path(cache_dir)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.key = bytes_hash(self.VERSION, mesh_hash(mesh), repr(self.mach), repr(self.bref))
        self._dlm = None
        self.hits = self.misses = 0
        self.log = log

    def _file(self, k: float) -> Path:
        return self.dir / f"aic_{self.key}_{float(k).hex().replace('.', '_').replace('+', 'p').replace('-', 'm')}.npy"

    def __call__(self, k: float):
        f = self._file(k)
        if f.is_file():
            try:
                D = np.load(f, allow_pickle=False)
                if D.shape == (self.mesh.n, self.mesh.n):
                    self.hits += 1
                    return D
            except (OSError, ValueError):
                pass
        if self._dlm is None:
            from .dlm import DLM
            self._dlm = DLM(self.mesh, self.mach)
        D = self._dlm.aic(k, self.bref)
        self.misses += 1
        tmp = f.with_suffix(".tmp.npy")
        np.save(tmp, D)
        tmp.replace(f)
        return D
