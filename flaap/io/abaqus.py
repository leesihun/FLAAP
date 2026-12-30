"""Abaqus/Standard modal data: mesh from the ``.inp``, modes from the printed ``.dat`` (``structure abaqus``).

What is read
    ``.inp``  ``*NODE``, ``*ELEMENT`` (display), ``*NSET`` and ``*INCLUDE`` through the CalculiX deck reader
              (:func:`flaap.io.calculix.read_calculix_inp`, same keyword dialect), plus ``*TRANSFORM``
              (``TYPE=R | C | S``): Abaqus prints nodal displacements of transformed nodes in the local system,
              so those values are rotated back to the global axes.
    ``.dat``  the ``E I G E N V A L U E    O U T P U T`` table of the ``*FREQUENCY`` step (mode, eigenvalue,
              rad/time, cycles/time, GENERALIZED MASS, [composite modal damping]) and, per mode
              (``E I G E N V A L U E    N U M B E R   n``), the ``N O D E   O U T P U T`` tables of the
              ``*NODE PRINT`` request: header ``NODE FOOT- U1 U2 U3 UR1 UR2 UR3`` (any subset, also separate
              ``U`` and ``UR`` tables), rows ``node [footnote] values``.  ``MAXIMUM`` / ``MINIMUM`` /
              ``AT NODE`` summary lines, page headers and repeated column headers after page breaks are skipped;
              nodes that are not printed (zero rows suppressed) are zero.  Several frequency steps: the last
              one is read.

Eigenvectors are printed in the ``.dat`` only when the frequency step asks for them::

    *STEP
    *FREQUENCY, EIGENSOLVER=LANCZOS
    10
    *NODE PRINT, FREQUENCY=1
    U, UR
    *END STEP

Generalized masses: the GENERALIZED MASS column (Abaqus normalises the eigenvectors to a largest displacement
of 1 by default, so this value is needed), else the rule of :func:`flaap.io.modal_import.resolve_gen_mass`.
The ``.dat`` has no unit system: the config ``units`` (or ``length_scale`` / ``mass_scale``) applies.

Not read: the binary ``.odb`` and ``.fil`` files (convert to ``.dat`` output or export a universal file),
inputs organised in parts and assemblies (``*PART`` / ``*INSTANCE``: write a flat input with Abaqus/CAE
"Do not use parts and assemblies in input files"), ``*SYSTEM`` and ``*NODE, SYSTEM=`` coordinate input.

Layout source: Abaqus Analysis User's Guide ("Natural frequency extraction", "Output to the data file") and
the CalculiX ``.dat`` of the same family; no solver-written Abaqus ``.dat`` was available to check this
reader - it is tested with files of :func:`write_abaqus_dat` only.
"""
from __future__ import annotations

import os
import re

import numpy as np

from ..structures.modal import ModalModel
from .calculix import _deck_lines, _kw, deck_surface, read_calculix_inp
from .modal_import import BadRowError, ImportFormatError, assemble, pick_modes, resolve_gen_mass
from .nastran import Frame

__all__ = ["read_abaqus_modal", "probe_abaqus", "scan_abaqus_dat", "write_abaqus_dat", "write_abaqus_inp",
           "NODE_PRINT_REQUEST"]

NODE_PRINT_REQUEST = "*NODE PRINT, FREQUENCY=1 / U, UR (data line) inside the *FREQUENCY step"
_SPACED = re.compile(r"(?:[A-Z] ){4}[A-Z]")
_EIGOUT = re.compile(r"E\s?I\s?G\s?E\s?N\s?V\s?A\s?L\s?U\s?E\s+O\s?U\s?T\s?P\s?U\s?T")
_EIGNUM = re.compile(r"E I G E N V A L U E\s+N U M B E R\s+(\d+)")
_MODENUM = re.compile(r"^\s*MODE\s+(?:NUMBER|NO\.?)\s*[:=]?\s*(\d+)\s*$", re.I)
_NODEOUT = re.compile(r"N O D E\s+O U T P U T")
_DOF = {"U1": 0, "U2": 1, "U3": 2, "UR1": 3, "UR2": 4, "UR3": 5}
_HINT = ("Ask for the eigenvectors in the .dat: inside the *FREQUENCY step add\n    *NODE PRINT, FREQUENCY=1\n"
         "    U, UR\n(the .odb / .fil binary results are not read by FLAAP)")


def _num(t: str) -> float:
    t = t.strip().replace("D", "E").replace("d", "e")
    try:
        return float(t)
    except ValueError:
        m = re.fullmatch(r"([-+]?(?:\d+\.?\d*|\.\d+))([-+]\d+)", t)          # 1.234-105 (no E)
        if m:
            return float(m.group(1) + "E" + m.group(2))
        raise


def _nums(tokens) -> list[float] | None:
    try:
        return [_num(t) for t in tokens]
    except ValueError:
        return None


def scan_abaqus_dat(path: str) -> dict:
    """``{"tables": [[(mode, eigenvalue, rad, cycles, gen mass or nan)], ...], "vectors": [{mode: {node: (6,)}}],
    "components": set of DOF indices, "eig_steps": number of eigenvalue tables}``; ``vectors[k]`` belongs to
    ``tables[k]``."""
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
    if not raw.strip():
        raise ImportFormatError(f"{path}: empty file")
    if b"\x00" in raw[:4096]:
        raise ImportFormatError(f"{path}: binary file; FLAAP reads the printed .dat of Abaqus, not the .odb / .fil")
    tables: list[list] = []
    vectors: list[dict] = []
    comps: set = set()
    state = None                 # "eig" | "mode" | None
    mode = None
    labels = None                # DOF indices of the current node table
    for no, ln in enumerate(raw.decode("latin-1").replace("\f", "\n").splitlines(), 1):
        up = ln.upper()
        if _SPACED.search(up):
            if _EIGOUT.search(up):
                tables.append([])
                vectors.append({})
                state, mode, labels = "eig", None, None
                continue
            m = _EIGNUM.search(up)
            if m and tables:
                state, mode, labels = "mode", int(m.group(1)), None
                vectors[-1].setdefault(mode, {})
                continue
            if _NODEOUT.search(up):
                labels = None
                continue
            if state == "eig" and tables[-1]:
                state = None                         # participation factors, effective mass, next step ...
            elif state == "mode" and not _NODEOUT.search(up) and labels is not None:
                labels = None                        # element output etc. of the mode
            continue
        m = _MODENUM.match(ln)
        if m and tables and state != "eig":
            state, mode, labels = "mode", int(m.group(1)), None
            vectors[-1].setdefault(mode, {})
            continue
        t = ln.split()
        if not t:
            continue
        if state == "eig":
            if t[0].isdigit() and 4 <= len(t) <= 7:
                v = _nums(t[1:])
                if v is not None and len(v) >= 3:
                    gm = v[3] if len(v) >= 4 else float("nan")
                    tables[-1].append((int(t[0]), v[0], v[1], v[2], gm))
            continue
        if state != "mode":
            continue
        if t[0].upper() == "NODE" and any(x.upper() in _DOF for x in t):
            labels = [_DOF[x.upper()] for x in t if x.upper() in _DOF]
            continue
        if labels is None:
            continue
        if not t[0].isdigit():                       # NOTE, MAXIMUM, MINIMUM, AT NODE, page headers
            if len(t) == len(labels) + 1 and not t[0].upper().startswith(("MAX", "MIN", "AT")) and _nums(t[1:]):
                raise BadRowError(f"{path}: line {no}: {t[0]!r} stands where a node number belongs "
                                        f"(mode {mode}): '{ln.strip()[:80]}'")
            continue
        rest = t[1:]
        if len(rest) == len(labels) + 1:
            rest = rest[1:]                          # footnote column
        v = _nums(rest)
        if len(rest) != len(labels):
            if v and len(rest) < len(labels):        # otherwise a page header that starts with a number
                raise BadRowError(f"{path}: line {no}: node {t[0]} of mode {mode} has {len(rest)} of "
                                        f"{len(labels)} values: '{ln.strip()[:80]}'")
            continue
        if v is None:
            if any(_nums([x]) for x in rest):
                raise BadRowError(f"{path}: line {no}: node {t[0]} of mode {mode} has text where a number "
                                        f"belongs: '{ln.strip()[:80]}'")
            continue
        row = vectors[-1][mode].setdefault(int(t[0]), np.zeros(6))
        row[labels] = v
        comps.update(labels)
    return {"tables": tables, "vectors": vectors, "components": comps, "eig_steps": len(tables)}


def _step(sc: dict, path: str, say=None) -> tuple[list, dict]:
    tabs = [(t, v) for t, v in zip(sc["tables"], sc["vectors"]) if t]
    if not tabs:
        raise ImportFormatError(f"{path}: it has no 'E I G E N V A L U E    O U T P U T' table, so it is not the .dat "
                                "of an Abaqus *FREQUENCY step")
    if len(tabs) > 1 and say is not None:
        say(f"  abaqus: {len(tabs)} frequency steps in the .dat; the last one is read")
    return tabs[-1]


def probe_abaqus(path: str) -> dict:
    """Cheap inventory for the preflight: modes in the eigenvalue table, modes with eigenvectors, components."""
    sc = scan_abaqus_dat(path)
    tabs = [(t, v) for t, v in zip(sc["tables"], sc["vectors"]) if t]
    if not tabs:
        return {"nmodes": 0, "nvectors": 0, "freq_hz": [], "gen_mass_missing": 0, "components": [], "steps": 0,
                "why": f"{path}: it has no 'E I G E N V A L U E    O U T P U T' table, so it is not the .dat of a "
                        "*FREQUENCY step"}
    tab, vec = tabs[-1]
    nvec = sum(1 for d in vec.values() if d)
    return {"nmodes": len(tab), "nvectors": nvec, "freq_hz": [r[3] for r in tab],
            "gen_mass_missing": int(sum(1 for r in tab if not r[4] > 0)), "components": sorted(sc["components"]),
            "steps": len(tabs), "why": None if nvec else f"{path}: eigenvalues but no eigenvectors. {_HINT}"}


def _companion_inp(dat: str) -> str | None:
    d = os.path.dirname(os.path.abspath(dat))
    stem = os.path.splitext(os.path.basename(dat))[0].lower()
    try:
        for n in sorted(os.listdir(d)):
            if n.lower() == stem + ".inp":
                return os.path.join(d, n)
    except OSError:
        pass
    return None


def _deck_checks(inp: str) -> list[tuple[str, np.ndarray]]:
    """Unsupported keywords -> ImportFormatError; returns the ``*TRANSFORM`` definitions ``(nset, Frame)``."""
    out, kw, opts = [], None, {}
    for s in _deck_lines(inp):
        if s.startswith("*"):
            kw, opts = _kw(s)
            if kw in ("*PART", "*INSTANCE", "*ASSEMBLY"):
                raise ImportFormatError(f"{inp}: {kw} - inputs with parts and assemblies are not read (node numbers "
                                        "are local to each instance). Write a flat input: Abaqus/CAE Model > Edit "
                                        "Attributes > 'Do not use parts and assemblies in input files'")
            if kw == "*SYSTEM" or (kw == "*NODE" and opts.get("SYSTEM", "R").upper() != "R"):
                raise ImportFormatError(f"{inp}: {kw}{', SYSTEM=' + opts['SYSTEM'] if 'SYSTEM' in opts else ''}: node "
                                        "coordinates in a local system are not supported; give *NODE coordinates "
                                        "in the global system")
            if kw == "*NMAP":
                raise ImportFormatError(f"{inp}: *NMAP (mapped node coordinates) is not supported")
            continue
        if kw == "*TRANSFORM":
            typ = opts.get("TYPE", "R").upper()[:1]
            v = _nums([x for x in s.split(",") if x.strip()])
            if v is None or len(v) < 6:
                raise ImportFormatError(f"{inp}: *TRANSFORM data line {s!r}: six numbers expected")
            a, b = np.array(v[:3]), np.array(v[3:6])
            if typ == "R":              # a on local x, b in local x-y plane, origin = global origin
                ex = a / np.linalg.norm(a)
                ez = np.cross(a, b)
                if np.linalg.norm(ez) == 0:
                    raise ImportFormatError(f"{inp}: *TRANSFORM points a and b are collinear")
                ez /= np.linalg.norm(ez)
                fr = Frame("R", np.zeros(3), np.array([ex, np.cross(ez, ex), ez]))
            elif typ in "CS":           # C: a, b on the cylinder axis; S: a centre, b on the polar axis
                ez = b - a
                if np.linalg.norm(ez) == 0:
                    raise ImportFormatError(f"{inp}: *TRANSFORM points a and b coincide")
                ez = ez / np.linalg.norm(ez)
                ref = np.eye(3)[int(np.argmin(np.abs(ez)))]
                ex = np.cross(ref, ez)
                ex /= np.linalg.norm(ex)
                fr = Frame(typ, a, np.array([ex, np.cross(ez, ex), ez]))
            else:
                raise ImportFormatError(f"{inp}: *TRANSFORM, TYPE={opts.get('TYPE')}: unknown type")
            out.append((opts.get("NSET", "").upper(), fr))
            kw = None                   # one data line
    return out


def read_abaqus_modal(dat: str, inp: str | None = None, nmodes: int | None = None, *, length_scale: float = 1.0,
                      mass_scale: float = 1.0, transform=None, origin=(0.0, 0.0, 0.0), modal_mass=None,
                      rigid: bool = False, skip_below_hz: float = 1e-3, log=None) -> ModalModel:
    """Modal model from an Abaqus ``.dat`` (eigenvalue table + ``*NODE PRINT`` eigenvectors) and its ``.inp``.

    ``inp`` default: the ``.inp`` with the name of the ``.dat`` next to it.  Units of both files: the config's
    (``length_scale`` / ``mass_scale`` to SI).  Other arguments as :func:`flaap.io.nastran_pch.read_pch_modal`.
    """
    say = log if log is not None else (lambda s: None)
    tag = "abaqus"
    sc = scan_abaqus_dat(dat)
    tab, vec = _step(sc, dat, say)
    rows = {r[0]: r for r in tab}
    have = sorted(n for n, d in vec.items() if d and n in rows)
    if not have:
        raise ImportFormatError(f"{dat}: {len(tab)} eigenvalues but no eigenvector (N O D E   O U T P U T) tables. "
                                + _HINT)
    missing = [r[0] for r in tab if r[0] not in have]
    if missing:
        say(f"  {tag}: modes {missing[:10]} of the eigenvalue table have no printed eigenvectors and are skipped")
    f = np.array([rows[n][3] for n in have])
    lam = np.array([rows[n][1] for n in have])
    neg = [n for n, l, x in zip(have, lam, f) if l < 0 and x >= skip_below_hz]
    if neg:
        say(f"  {tag}: WARNING modes {neg} have negative eigenvalues; they are read with frequency |f|")
    keep = pick_modes(f, nmodes, rigid, skip_below_hz, say, tag)
    nrig = sum(1 for i in keep if abs(f[i]) < skip_below_hz)
    numbers = [have[i] for i in keep]
    f = f[keep]
    if not {3, 4, 5} & sc["components"]:
        say(f"  {tag}: no rotations (UR1-UR3) printed: rotations are zero (add UR to the *NODE PRINT request for "
            "beam / stick models)")
    gm = resolve_gen_mass([rows[n][4] for n in numbers], modal_mass, len(numbers), say, tag, modes=numbers)
    inp = inp or _companion_inp(dat)
    if not inp:
        raise ImportFormatError(f"{dat}: the node coordinates are in the input file: give bulk_file = the .inp of "
                                "the run (no .inp with the same name next to the .dat)")
    if not os.path.isfile(inp):
        raise ImportFormatError(f"bulk_file {inp}: file not found")
    transforms = _deck_checks(inp)
    try:
        deck = read_calculix_inp(inp)
    except (OSError, ValueError) as exc:
        raise ImportFormatError(f"{inp}: cannot be read as an Abaqus input ({exc})") from None
    want = sorted(set().union(*(vec[n].keys() for n in numbers)))
    ids = [g for g in want if g in deck["nodes"]]
    if not ids:
        raise ImportFormatError(f"{inp}: none of the {len(want)} printed nodes has a *NODE line (wrong .inp?)")
    if len(ids) < len(want):
        say(f"  {tag}: {len(want) - len(ids)} printed nodes have no *NODE line in {os.path.basename(inp)} and are "
            "dropped")
    xyz = np.array([deck["nodes"][g] for g in ids], float)
    sh = np.zeros((len(ids), 6, len(numbers)))
    for c, n in enumerate(numbers):
        d = vec[n]
        for r, g in enumerate(ids):
            if g in d:
                sh[r, :, c] = d[g]
    pos = {g: r for r, g in enumerate(ids)}
    ntr = 0
    for nset, fr in transforms:
        nodes = deck["nsets"].get(nset)
        if nodes is None:
            raise ImportFormatError(f"{inp}: *TRANSFORM, NSET={nset}: node set not defined")
        for g in nodes:
            r = pos.get(int(g))
            if r is None:
                continue
            A = fr.axes_at(xyz[r])                       # rows: local output directions in global
            sh[r, :3] = A.T @ sh[r, :3]
            sh[r, 3:] = A.T @ sh[r, 3:]
            ntr += 1
    if ntr:
        say(f"  {tag}: {ntr} nodes with *TRANSFORM output systems rotated to the global axes")
    labels = [f"{'rigid' if k < nrig else 'mode'}{n}" for k, n in enumerate(numbers)]
    mm = assemble(np.asarray(ids, int), xyz, sh, f, gm, length_scale=length_scale, mass_scale=mass_scale,
                  transform=transform, origin=origin, labels=labels, name="abaqus", rigid_count=nrig)
    surf = deck_surface(deck, ids)
    mm.elements = {k: np.asarray(v).tolist() for k, v in surf.items() if len(v)}
    mm.info = {"transformed_nodes": ntr, "steps": sc["eig_steps"], "components": sorted(sc["components"])}
    say(f"  {tag}: {os.path.basename(dat)} + {os.path.basename(inp)}: {len(ids)} nodes, {len(numbers)} modes")
    return mm


# ----------------------------------------------------------------------------------------------- writers
def _ids(modal, node_ids):
    n = modal.nodes.shape[0]
    return np.asarray(node_ids if node_ids is not None else
                      (modal.node_ids if modal.node_ids is not None else np.arange(1, n + 1)), int)


def write_abaqus_dat(modal: ModalModel, path: str, *, units: str = "si", node_ids=None, transforms=None,
                     page_lines: int | None = 60, rotations: bool = True, split_ur: bool = False) -> str:
    """Write the modes of ``modal`` (SI) as the printed output of an Abaqus ``*FREQUENCY`` step with
    ``*NODE PRINT`` U (and UR): eigenvalue table with generalized masses, a participation-factor table, one
    node table per mode.  ``units``: unit system of the file.  ``transforms``: ``{node id: (3, 3) rows = local
    axes}`` -> those nodes are printed in their local system (as Abaqus does for ``*TRANSFORM``).
    ``page_lines``: a page break (form feed, page header, repeated column header) every that many table rows.
    ``split_ur``: print U and UR as two tables per mode."""
    from .modal_import import unit_scales
    ls, ms = unit_scales(units)
    sh = np.asarray(modal.shapes, float).copy()
    sh[:, :3] /= ls
    gm = np.asarray(modal.gen_mass, float) / (ms * ls ** 2)
    om = np.asarray(modal.omega, float)
    ids = _ids(modal, node_ids)
    nn, _, nm = sh.shape
    if transforms:
        pos = {int(g): r for r, g in enumerate(ids)}
        for g, A in transforms.items():
            r = pos[int(g)]
            A = np.asarray(A, float)
            sh[r, :3] = A @ sh[r, :3]
            sh[r, 3:] = A @ sh[r, 3:]
    L: list[str] = []
    page = [1]

    def brk(header: list[str]):
        page[0] += 1
        L.append("\f")
        L.append(f"{'':60s}Abaqus/Standard (written by flaap.io.abaqus)          PAGE {page[0]:6d}")
        L.append("")
        L.extend(header)

    L += ["", "     Abaqus/Standard data file written by flaap.io.abaqus.write_abaqus_dat", "",
          "                              S T E P       1     C A L C U L A T I O N   O F   E I G E N V A L U E S",
          "", "                                     F O R   N A T U R A L   F R E Q U E N C I E S", "",
          "", "                              E I G E N V A L U E    O U T P U T", ""]
    head = [" MODE NO      EIGENVALUE              FREQUENCY         GENERALIZED MASS   COMPOSITE MODAL DAMPING",
            "                                (RAD/TIME)   (CYCLES/TIME)", ""]
    L += head
    for m in range(nm):
        if page_lines and m and m % page_lines == 0:
            brk(head)
        L.append(f"{m + 1:8d}{om[m] ** 2:18.6E}{om[m]:15.6E}{om[m] / (2 * np.pi):15.6E}{gm[m]:18.6E}"
                 f"{0.0:15.6E}")
    L += ["", "", "                        P A R T I C I P A T I O N   F A C T O R S", "",
          " MODE NO     X-COMPONENT    Y-COMPONENT    Z-COMPONENT   X-ROTATION     Y-ROTATION     Z-ROTATION", ""]
    for m in range(nm):
        L.append(f"{m + 1:8d}" + "".join(f"{0.0:15.6E}" for _ in range(6)))
    L.append("")
    tables = [(("U1", "U2", "U3", "UR1", "UR2", "UR3"), slice(0, 6))] if rotations and not split_ur else \
        [(("U1", "U2", "U3"), slice(0, 3))] + ([(("UR1", "UR2", "UR3"), slice(3, 6))] if rotations else [])
    for m in range(nm):
        L += ["", f"                              E I G E N V A L U E    N U M B E R   {m + 1:5d}", "",
              f"                                      FREQUENCY = {om[m] / (2 * np.pi):14.6E} CYCLES/TIME", ""]
        for labs, cols in tables:
            L += ["", "                                       N O D E   O U T P U T", "",
                  "    THE FOLLOWING TABLE IS PRINTED FOR ALL NODES", ""]
            hd = ["    NODE FOOT-" + "".join(f"{x:>15s}" for x in labs), "         NOTE", ""]
            L += hd
            for r in range(nn):
                if page_lines and r and r % page_lines == 0:
                    brk(hd)
                note = "  T" if transforms and int(ids[r]) in transforms else "   "
                L.append(f"{int(ids[r]):8d}{note}" + "".join(f"{x:15.6E}" for x in sh[r, cols, m]))
            blk = sh[:, cols, m]
            L += ["", " MAXIMUM   " + "".join(f"{x:15.6E}" for x in blk.max(axis=0)),
                  " AT NODE   " + "".join(f"{int(ids[i]):15d}" for i in blk.argmax(axis=0)), "",
                  " MINIMUM   " + "".join(f"{x:15.6E}" for x in blk.min(axis=0)),
                  " AT NODE   " + "".join(f"{int(ids[i]):15d}" for i in blk.argmin(axis=0)), ""]
    L += ["", "          THE ANALYSIS HAS BEEN COMPLETED", ""]
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return str(path)


def write_abaqus_inp(modal: ModalModel, path: str, elements: dict | None = None, *, units: str = "si",
                     node_ids=None, transforms=None, nmodes: int | None = None) -> str:
    """Mesh part of an Abaqus input for :func:`read_abaqus_modal`: ``*NODE`` (global coordinates, file units),
    ``*ELEMENT`` S4R / S3 / B31 (display), ``*NSET`` + ``*TRANSFORM, TYPE=R`` for ``transforms`` (``{node id:
    (3, 3) rows = local axes}``) and, as comment lines, the ``*FREQUENCY`` step with the ``*NODE PRINT`` request
    FLAAP needs (materials and sections of the real model are not part of this file)."""
    from .modal_import import unit_scales
    ls, _ = unit_scales(units)
    nodes = np.asarray(modal.nodes, float) / ls
    ids = _ids(modal, node_ids)
    el = elements if elements is not None else getattr(modal, "elements", None) or {}
    L = ["*HEADING", f"FLAAP modal model mesh (units {units}) written by flaap.io.abaqus.write_abaqus_inp",
         "*NODE, NSET=NALL"]
    L += [f"{int(g)}, {x[0]:.12g}, {x[1]:.12g}, {x[2]:.12g}" for g, x in zip(ids, nodes)]
    eid = 0
    for kind, typ in (("quads", "S4R"), ("tris", "S3"), ("edges", "B31")):
        if len(el.get(kind, [])):
            L.append(f"*ELEMENT, TYPE={typ}, ELSET=E{typ}")
            for e in el[kind]:
                eid += 1
                L.append(f"{eid}, " + ", ".join(str(int(ids[int(i)])) for i in e))
    groups: dict = {}
    for g, A in (transforms or {}).items():
        A = np.asarray(A, float)
        groups.setdefault(tuple(np.round(A, 12).ravel()), (A, []))[1].append(int(g))
    for k, (A, gs) in enumerate(groups.values(), 1):
        L.append(f"*NSET, NSET=TR{k}")
        L += [", ".join(str(g) for g in gs[j:j + 16]) for j in range(0, len(gs), 16)]
        L.append(f"*TRANSFORM, NSET=TR{k}, TYPE=R")
        L.append(", ".join(f"{x:.15g}" for x in np.r_[A[0], A[1]]))
    L += ["** The eigenvectors are read from the .dat of a frequency step with this output request:",
          "** *STEP", "** *FREQUENCY, EIGENSOLVER=LANCZOS", f"** {nmodes or modal.shapes.shape[2]}",
          "** *NODE PRINT, FREQUENCY=1", "** U, UR", "** *END STEP"]
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return str(path)
