"""Nastran punch file (``.pch``) eigenvectors (``structure nastran_pch``).

What is read (layout: MSC / NX Nastran punch output of ``DISPLACEMENT(PUNCH) = ALL`` / ``VECTOR(PUNCH)`` in a
SOL 103 run; checked against a solver-written punch of the pyNastran model collection)::

    $TITLE   = ...                                                                 1
    $SUBTITLE= ...                                                                 2
    $LABEL   = ...                                                                 3
    $EIGENVECTOR                                                                   4
    $REAL OUTPUT                                                                   5
    $SUBCASE ID =           1                                                      6
    $EIGENVALUE =  3.9478418E+02  MODE =     1                                     7
             1       G      0.000000E+00      0.000000E+00      2.754819E-01       8
    -CONT-                  9.244185E-03     -8.594752E-16      0.000000E+00       9

* one header + data block per mode; data lines ``(I10, 7X, A1, 3(1PE18.6), I8)`` followed by ``-CONT-`` lines
  (columns 73-80 are the card sequence number and are cut off before the numbers are read);
* ``$REAL OUTPUT``: 2 lines per grid (T1 T2 T3 / R1 R2 R3), ``omega = sqrt(eigenvalue)``;
* ``$REAL-IMAGINARY OUTPUT`` / ``$MAGNITUDE-PHASE OUTPUT`` (complex eigenvalue runs, ``$EIGENVALUE = (re, im)``):
  4 lines per grid; the complex mode is reduced to a real one (:func:`flaap.io.modal_import.real_mode`) and
  ``omega = |eigenvalue|``;
* scalar points (``S``) and every other block (``$DISPLACEMENTS``, ``$SPCF``, element output, ...) are skipped;
* SORT2 punch output (``$POINT ID =``) is not read (error with the request to use SORT1).

The punch file has no grid coordinates and no generalized masses:

* GRIDs, coordinate frames (CP / CD, CORD1x / CORD2x) and display elements come from a bulk data file, read by
  :func:`flaap.io.nastran.read_bulk` exactly like the ``.f06`` path (``bulk`` argument, else a file with the
  name of the punch file and a bulk extension next to it);
* generalized masses come from the REAL EIGENVALUES table of the run's ``.f06`` when one is given or lies next
  to the punch file under the same name, else from the rule of :func:`flaap.io.modal_import.resolve_gen_mass`
  (``modal_mass``; unit mass - right for the Nastran default ``NORM = MASS`` - with a warning).
"""
from __future__ import annotations

import os
import re

import numpy as np
from ..errors import id_phrase as _id_phrase, number_list as _number_list

from ..notices import warn
from ..structures.modal import ModalModel
from .modal_import import BadRowError, ImportFormatError, assemble, missing_rows, pick_modes, real_mode, \
    resolve_gen_mass
from .nastran import BulkModel, _FLOAT, _f, companion_bulk, read_bulk, read_eigenvalues

__all__ = ["read_pch_modal", "write_pch", "write_bulk_grids", "probe_pch", "scan_pch", "grid_modal"]

_EIG = re.compile(r"EIGENVALUE\s*=\s*(.*?)\s*MODE\s*=\s*(\d+)", re.I)
_SUB = re.compile(r"SUBCASE\s+ID\s*=\s*(\d+)", re.I)
_SKIP_KEYS = ("TITLE", "SUBTITLE", "LABEL")


def scan_pch(path: str) -> dict:
    """``{"modes": [...], "blocks": {name: count}, "sort2": bool}``; a mode is ``{"number", "eigenvalue",
    "subcase", "complex", "polar", "data": {grid id: (6,) real or complex}}``."""
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
    if not raw.strip():
        raise ImportFormatError(f"{path}: empty file")
    if b"\x00" in raw[:4096]:
        raise ImportFormatError(f"{path}: binary file, not a Nastran punch file (for an .op2 use structure "
                                "nastran_op2)")
    modes: list[dict] = []
    blocks: dict[str, int] = {}
    kind = None            # block name of the current header ("EIGENVECTOR", "DISPLACEMENTS", ...)
    fmt = "real"
    sub = None
    cur = None             # mode being filled
    gid, vals, need = None, [], 6
    sort2 = False
    ndata = 0

    def flush():
        nonlocal gid, vals
        if cur is not None and gid is not None and len(vals) < need:
            raise BadRowError(f"{path}: grid {gid} of mode {cur['number']} has {len(vals)} of {need} values (a "
                                    "line of the punch file is cut or missing)")
        if cur is not None and gid is not None:
            a = np.asarray(vals[:need], float)
            if need == 12:
                a = a[:6] + 1j * a[6:] if not cur["polar"] else a[:6] * np.exp(1j * np.radians(a[6:]))
            cur["data"][gid] = a
        gid, vals = None, []

    for ln in raw.decode("latin-1").splitlines():
        if not ln.strip():
            continue
        body = ln[:72]
        if ln[0] == "$":
            flush()
            text = body[1:].strip()
            up = text.upper()
            if up.startswith(_SKIP_KEYS):
                if up.startswith("TITLE"):
                    kind, cur, fmt, need = None, None, "real", 6
                continue
            m = _SUB.match(up)
            if m:
                sub = int(m.group(1))
                continue
            m = _EIG.match(up)
            if m:
                cur = None
                if kind == "EIGENVECTOR":
                    num = [_f(x) for x in _FLOAT.findall(m.group(1))]
                    if num:
                        lam = complex(num[0], num[1]) if len(num) > 1 else float(num[0])
                        cur = {"number": int(m.group(2)), "eigenvalue": lam, "subcase": sub, "complex": fmt != "real",
                               "polar": fmt == "polar", "data": {}}
                        modes.append(cur)
                continue
            if up.endswith("OUTPUT") and ("REAL" in up or "MAGNITUDE" in up):
                fmt = "polar" if "MAGNITUDE" in up else "complex" if "IMAGINARY" in up else "real"
                need = 6 if fmt == "real" else 12
                continue
            if up.startswith("POINT ID"):
                sort2 = True
                cur = None
                continue
            if "=" not in up and up:
                kind = up
                blocks[up] = blocks.get(up, 0) + 1
                cur = None
            continue
        if cur is None:
            continue
        try:
            if body.startswith("-CONT-"):
                if gid is not None:
                    vals += [_f(x) for x in body[6:].split()]
                continue
            flush()
            t = body.split()
            if len(t) < 3:
                continue
            if t[1].upper() != "G":            # scalar / extra points
                continue
            gid = int(t[0])
            vals = [_f(x) for x in t[2:]]
            ndata += 1
        except ImportFormatError:
            raise
        except ValueError:
            raise BadRowError(f"{path}: the eigenvector line '{body.strip()[:80]}' has text where a number "
                                    "belongs") from None
    flush()
    return {"modes": [m for m in modes if m["data"]], "blocks": blocks, "sort2": sort2, "ndata": ndata}


def _pick_subcase(modes: list[dict], subcase, say, path) -> list[dict]:
    subs = []
    for m in modes:
        if m["subcase"] not in subs:
            subs.append(m["subcase"])
    if subcase is not None:
        if int(subcase) not in subs:
            raise ImportFormatError(f"{path}: no eigenvectors of subcase {subcase} (subcases in the file: {subs})")
        sel = int(subcase)
    else:
        sel = subs[0]
        if len(subs) > 1:
            say(f"  nastran_pch: eigenvectors of subcases {subs}; subcase {sel} is read (key subcase picks another)")
    out, seen = [], set()
    for m in modes:
        if m["subcase"] == sel and m["number"] not in seen:
            seen.add(m["number"])
            out.append(m)
    return out


def _why_none(sc: dict, path: str) -> str:
    if sc["sort2"]:
        return (f"{path}: the punch file is in SORT2 order ($POINT ID = ...); FLAAP reads SORT1 eigenvectors "
                "with one block per mode; request the displacements as SORT1 punch output in the case control")
    have = ", ".join(f"${k} x {n}" for k, n in list(sc["blocks"].items())[:6]) or "no $ header lines"
    return (f"{path}: it has no eigenvector blocks, that is $EIGENVECTOR blocks with a '$EIGENVALUE = ... MODE = n' "
            f"line. The file has {have}. Request the modes as punch output of the displacements in the SOL 103 "
            "case control")


def _freq(m: dict) -> tuple[float, float]:
    lam = m["eigenvalue"]
    if isinstance(lam, complex):
        w = abs(lam)
        return w / (2 * np.pi), (-lam.real / w if w > 0 else 0.0)
    return float(np.sqrt(abs(lam))) / (2 * np.pi), 0.0


def probe_pch(path: str) -> dict:
    """Cheap inventory for the preflight."""
    sc = scan_pch(path)
    modes = sc["modes"]
    subs = sorted({m["subcase"] for m in modes if m["subcase"] is not None})
    first = [m for m in modes if m["subcase"] == modes[0]["subcase"]] if modes else []
    return {"nmodes": len({m["number"] for m in first}), "freq_hz": [_freq(m)[0] for m in first],
            "complex": int(sum(1 for m in first if m["complex"])), "subcases": subs, "blocks": dict(sc["blocks"]),
            "sort2": sc["sort2"], "ngrids": len(first[0]["data"]) if first else 0,
            "why": None if modes else _why_none(sc, path)}


def find_bulk(path: str, want: set, bulk: str | None, say, tag: str) -> BulkModel:
    """The bulk data with the GRIDs of ``want``: ``bulk`` or a same-name bulk file next to ``path``."""
    srcs = [str(bulk)] if bulk else companion_bulk(str(path))
    tried = []
    best = None
    for src in srcs:
        if not os.path.isfile(src):
            raise ImportFormatError(f"bulk_file {src}: file not found")
        try:
            cand = read_bulk(src)
        except (OSError, ValueError) as exc:
            tried.append(f"{os.path.basename(src)}: {exc}")
            continue
        hit = len(want.intersection(cand.grids)) + len(want.intersection(cand.unresolved))
        tried.append(f"{os.path.basename(src)}: {len(cand.grids) + len(cand.unresolved)} GRID cards, {hit} of the "
                     f"{len(want)} result grids")
        if hit and (best is None or hit > best[1]):
            best = (cand, hit)
        if hit == len(want):
            break
    if best is None:
        raise ImportFormatError(
            f"{path}: no grid coordinates for the {len(want)} grids with mode shape data"
            + (f" ({'; '.join(tried)})" if tried else " (no bulk data file with the same name next to it)")
            + ". The file carries no GRID coordinates: give bulk_file = the .bdf / .dat with the GRID cards of the run")
    bm = best[0]
    if bm.missing_includes:
        say(f"  {tag}: WARNING INCLUDE file(s) not found in {bm.source}: {bm.missing_includes}")
    say(f"  {tag}: GRID coordinates from {bm.source}")
    return bm


def grid_modal(bm: BulkModel, vecs: list, freq_hz, gen_mass, *, labels, tag: str, say, length_scale: float = 1.0,
               mass_scale: float = 1.0, transform=None, origin=(0.0, 0.0, 0.0), rigid_count: int = 0,
               name: str = "nastran") -> ModalModel:
    """ModalModel from Nastran grid data: ``vecs`` = one ``{grid id: (6,) values in the grid's output frame}`` per
    mode, ``bm`` = GRIDs / frames / display elements (:class:`flaap.io.nastran.BulkModel`).  CP frames are
    already resolved in ``bm``; CD (rectangular, cylindrical, spherical) output frames are rotated to basic, as
    in :func:`flaap.io.nastran.read_f06_modal`."""
    want = sorted(set().union(*(d.keys() for d in vecs)))
    wset = set(want)
    bad = sorted({cp for g, cp in bm.unresolved.items() if g in wset})
    if bad:
        raise ImportFormatError(f"{bm.source}: GRIDs use coordinate frame(s) CP = {_number_list(bad)} that are not defined "
                                "(CORD1R/C/S or CORD2R/C/S with a resolvable RID / grids)")
    ids = [g for g in want if g in bm.grids]
    if not ids:
        raise ImportFormatError(f"no grid coordinates: none of the {len(want)} grids with mode shape data is among "
                                f"the {len(bm.grids)} GRID cards of {bm.source}")
    if len(ids) < len(want):
        say(f"  {tag}: {len(want) - len(ids)} of {len(want)} grids with mode shape data have no GRID card in "
            f"{bm.source} and are dropped")
    cds = {g: bm.cd[g] for g in ids if g in bm.cd}
    unknown = sorted({cd for cd in cds.values() if cd not in bm.frames})
    if unknown:
        raise ImportFormatError(f"GRID output frames CD = {_number_list(unknown)} are not defined in {bm.source} "
                                "(CORD1R/C/S or CORD2R/C/S)")
    xyz = np.array([bm.grids[g] for g in ids], float)
    rot = {r: bm.frames[cds[g]].axes_at(xyz[r]) for r, g in enumerate(ids) if g in cds}
    nm = len(vecs)
    sh = np.zeros((len(ids), 6, nm))
    nmiss = 0
    for c, d in enumerate(vecs):
        for r, g in enumerate(ids):
            v = d.get(g)
            if v is None:
                nmiss += 1
                continue
            A = rot.get(r)
            sh[r, :, c] = v if A is None else np.concatenate([A.T @ v[:3], A.T @ v[3:]])
    if nmiss:
        warn(missing_rows({k + 1: set(d) & set(ids) for k, d in enumerate(vecs)}, "shape values of grid"))
    if cds:
        kinds = sorted({bm.frames[c].kind for c in cds.values()})
        say(f"  {tag}: {len(cds)} grids with output frames (CD, CORD*{'/'.join(kinds)}) rotated to basic")
    ids = np.asarray(ids, int)
    if rigid_count:                             # free-free + rigid modes: a grid with no motion at all is an orphan
        live = np.abs(sh).max(axis=(1, 2)) > 0.0
        if not live.all():
            xyz, sh, ids = xyz[live], sh[live], ids[live]
    mm = assemble(ids, xyz, sh, freq_hz, gen_mass, length_scale=length_scale, mass_scale=mass_scale,
                  transform=transform, origin=origin, labels=labels, name=name, rigid_count=rigid_count)
    mm.grid_source = bm.source                                                  # for io.mass_matrix
    pos = {int(g): r for r, g in enumerate(ids)}
    mm.elements = {}
    for k, v in bm.elements.items():
        pids = bm.pids.get(k)
        ok = [all(g in pos for g in e) for e in v]
        el = [[pos[g] for g in e] for e, o in zip(v, ok) if o]
        if el:
            mm.elements[k] = el
            if pids is not None and len(pids) == len(v):
                mm.elements[k[:-1] + "_pid"] = [p for p, o in zip(pids, ok) if o]
    return mm


def f06_gen_mass(f06: str, numbers, omegas, subcase, say, tag: str):
    """Generalized masses of the modes ``numbers`` from the REAL EIGENVALUES table of ``f06`` (nan where the
    table has no such mode); None when the table does not belong to the same run (frequencies differ)."""
    try:
        ev = read_eigenvalues(str(f06), subcase)
    except (OSError, ValueError) as exc:
        say(f"  {tag}: no generalized masses from {os.path.basename(f06)} ({exc})")
        return None
    row = {int(m): i for i, m in enumerate(ev.mode)}
    gm = np.full(len(numbers), np.nan)
    bad = []
    for k, (n, w) in enumerate(zip(numbers, omegas)):
        i = row.get(int(n))
        if i is None:
            continue
        if abs(abs(ev.omega[i]) - w) > 1e-3 * max(w, 1.0):
            bad.append(int(n))
            continue
        gm[k] = ev.gen_mass[i]
    if bad:
        say(f"  {tag}: WARNING the eigenvalue table of {os.path.basename(f06)} does not match modes {bad[:8]} of the "
            "result file (another run?); its generalized masses are not used")
        return None
    say(f"  {tag}: generalized masses from the REAL EIGENVALUES table of {os.path.basename(f06)}")
    return gm


def companion_f06(path: str) -> str | None:
    d = os.path.dirname(os.path.abspath(path))
    stem = os.path.splitext(os.path.basename(path))[0].lower()
    try:
        for n in sorted(os.listdir(d)):
            if n.lower() == stem + ".f06":
                return os.path.join(d, n)
    except OSError:
        pass
    return None


def read_pch_modal(pch: str, bulk: str | None = None, nmodes: int | None = None, *, frequency_file: str | None = None,
                   length_scale: float = 1.0, mass_scale: float = 1.0, transform=None, origin=(0.0, 0.0, 0.0),
                   modal_mass=None, rigid: bool = False, skip_below_hz: float = 1e-3, subcase: int | None = None,
                   log=None) -> ModalModel:
    """Modal model from a Nastran punch file with SORT1 eigenvectors + the bulk data with the GRIDs.

    ``bulk``: bulk data file (default: same name as the punch file, bulk extension).  ``frequency_file``: the
    ``.f06`` of the run for the generalized masses (default: same name ``.f06`` when present).  Scales,
    ``transform``, ``origin``, ``rigid``, ``nmodes`` and ``subcase`` as in
    :func:`flaap.io.nastran.read_f06_modal`; ``modal_mass`` as in
    :func:`flaap.io.modal_import.resolve_gen_mass`.
    """
    say = log if log is not None else (lambda s: None)
    tag = "nastran_pch"
    sc = scan_pch(pch)
    if not sc["modes"]:
        raise ImportFormatError(_why_none(sc, pch))
    modes = _pick_subcase(sc["modes"], subcase, say, pch)
    modes.sort(key=lambda m: m["number"])
    fz = [_freq(m) for m in modes]
    f = np.array([x[0] for x in fz])
    neg = [m["number"] for m, x in zip(modes, f) if not m["complex"] and m["eigenvalue"] < 0 and x >= skip_below_hz]
    if neg:
        say(f"  {tag}: WARNING modes {neg} have negative eigenvalues above {skip_below_hz} Hz (mechanism / "
            "insufficient constraints?); they are read as elastic modes of frequency |f|")
    keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, tag)
    nrig = sum(1 for i in keep if f[i] < skip_below_hz)
    modes = [modes[i] for i in keep]
    f = f[keep]
    vecs, mpcs = [], []
    for m in modes:
        ids = list(m["data"])
        Z = np.array([m["data"][g] for g in ids])
        if m["complex"]:
            _, mpc, theta = real_mode(Z[:, :3])
            Z = (Z * np.exp(-1j * theta)).real
            mpcs.append(mpc)
        vecs.append(dict(zip(ids, Z)))
    ncomplex = len(mpcs)
    if ncomplex:
        say(f"  {tag}: {ncomplex} complex mode(s) reduced to real modes (best real phase); modal phase collinearity "
            f"min {min(mpcs):.3f}")
        if min(mpcs) < 0.9:
            say(f"  {tag}: WARNING modal phase collinearity below 0.9: these are not close to real normal modes; "
                "the real shapes used for flutter are an approximation")
    numbers = [m["number"] for m in modes]
    file_gm = None
    f06 = frequency_file or companion_f06(pch)
    if frequency_file and not os.path.isfile(frequency_file):
        raise ImportFormatError(f"frequency_file {frequency_file}: file not found")
    if f06 and not ncomplex and (modal_mass is None or str(modal_mass).strip().lower() in ("file", "auto", "none")):
        file_gm = f06_gen_mass(f06, numbers, 2 * np.pi * f, subcase, say, tag)
    gm = resolve_gen_mass(file_gm, modal_mass, len(modes), say, tag, modes=numbers)
    if file_gm is None and modal_mass is None:
        amax = np.array([max(np.abs(v[:3]).max() for v in d.values()) for d in vecs])
        if np.allclose(amax, 1.0, atol=2e-6):
            say(f"  {tag}: WARNING the largest translation of every mode is 1.0: the eigenvectors look "
                "NORM = MAX / POINT normalised, for which the generalized mass is NOT 1")
    bm = find_bulk(pch, set().union(*(d.keys() for d in vecs)), bulk, say, tag)
    labels = [f"{'rigid' if k < nrig else 'mode'}{n}" for k, n in enumerate(numbers)]
    mm = grid_modal(bm, vecs, f, gm, labels=labels, tag=tag, say=say, length_scale=length_scale,
                    mass_scale=mass_scale, transform=transform, origin=origin, rigid_count=nrig, name="nastran_pch")
    mm.info = {"mpc": mpcs, "complex": ncomplex, "subcase": modes[0]["subcase"], "blocks": dict(sc["blocks"])}
    say(f"  {tag}: {os.path.basename(pch)}: {mm.nodes.shape[0]} grids, {len(modes)} modes"
        + (f" (subcase {modes[0]['subcase']})" if modes[0]["subcase"] is not None else ""))
    return mm


# ----------------------------------------------------------------------------------------------- writers
def write_pch(modal: ModalModel, path: str, *, units: str = "si", node_ids=None, subcase: int = 1,
              title: str = "FLAAP modes", phases=None, extra_blocks: bool = False) -> str:
    """Write the modes of ``modal`` (SI) as a SORT1 punch file in the layout Nastran writes.

    ``units``: FLAAP unit-system name of the file (translations are converted to its length unit).  ``phases``
    (rad per mode) writes ``$REAL-IMAGINARY OUTPUT`` blocks ``phi exp(i phase)`` with eigenvalue ``(0, omega)``.
    ``extra_blocks`` adds a ``$DISPLACEMENTS`` block in front (what a multi-subcase run punches), which a reader
    has to skip.  The punch format holds 7 significant digits (1PE18.6).
    """
    from .modal_import import unit_scales
    ls, _ = unit_scales(units)
    sh = np.asarray(modal.shapes, float).copy()
    sh[:, :3] /= ls
    nn, _, nm = sh.shape
    ids = np.asarray(node_ids if node_ids is not None else
                     (modal.node_ids if modal.node_ids is not None else np.arange(1, nn + 1)), int)
    L: list[str] = []

    def card(s):
        L.append(f"{s:<72.72s}{len(L) + 1:8d}")

    def head(block, fmt, extra=None):
        card(f"$TITLE   = {title}")
        card("$SUBTITLE= written by flaap.io.nastran_pch.write_pch")
        card("$LABEL   =")
        card(block)
        card(fmt)
        card(f"$SUBCASE ID = {subcase:11d}")
        if extra:
            card(extra)

    def rows(g, v):
        card(f"{int(g):10d}       G" + "".join(f"{x:18.6E}" for x in v[:3]))
        for k in range(3, len(v), 3):
            card("-CONT-            " + "".join(f"{x:18.6E}" for x in v[k:k + 3]))

    if extra_blocks:
        head("$DISPLACEMENTS", "$REAL OUTPUT")
        for g in ids:
            rows(g, np.zeros(6))
    for m in range(nm):
        w = float(modal.omega[m])
        if phases is None:
            head("$EIGENVECTOR", "$REAL OUTPUT", f"$EIGENVALUE = {w * w:14.7E}  MODE = {m + 1:5d}")
            for r, g in enumerate(ids):
                rows(g, sh[r, :, m])
        else:
            ph = float(np.atleast_1d(phases)[m % len(np.atleast_1d(phases))])
            head("$EIGENVECTOR", "$REAL-IMAGINARY OUTPUT",
                 f"$EIGENVALUE = ({0.0:15.7E},{w:15.7E}) MODE = {m + 1:5d}")
            for r, g in enumerate(ids):
                z = sh[r, :, m] * np.exp(1j * ph)
                rows(g, np.concatenate([z.real, z.imag]))
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return str(path)


def write_bulk_grids(modal: ModalModel, path: str, elements: dict | None = None, *, units: str = "si",
                     node_ids=None) -> str:
    """Companion bulk data for :func:`write_pch` / an OP2 without geometry: large-field ``GRID*`` cards (10
    significant digits) and free-field ``CQUAD4`` / ``CTRIA3`` / ``CROD`` cards of the display elements."""
    from .modal_import import unit_scales
    ls, _ = unit_scales(units)
    nodes = np.asarray(modal.nodes, float) / ls
    ids = np.asarray(node_ids if node_ids is not None else
                     (modal.node_ids if modal.node_ids is not None else np.arange(1, nodes.shape[0] + 1)), int)
    L = ["$ GRID coordinates and display elements written by flaap.io.nastran_pch.write_bulk_grids",
         f"$ units: {units}", "BEGIN BULK"]
    for g, x in zip(ids, nodes):
        L.append(f"GRID*   {int(g):16d}{'':16s}{x[0]:16.9E}{x[1]:16.9E}")
        L.append(f"*       {x[2]:16.9E}")
    el = elements if elements is not None else getattr(modal, "elements", None) or {}
    eid = 0
    for kind, card in (("quads", "CQUAD4"), ("tris", "CTRIA3")):
        for e in el.get(kind, []):
            eid += 1
            L.append(",".join([card, str(eid), "1"] + [str(int(ids[int(i)])) for i in e]))
    for e in el.get("edges", []):
        eid += 1
        L.append(",".join(["CROD", str(eid), "1"] + [str(int(ids[int(i)])) for i in e]))
    L.append("ENDDATA")
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return str(path)
