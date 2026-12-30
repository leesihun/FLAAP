"""Post-processing and matrix exports of a launcher run (config key ``export``).

``export vtk, tecplot, unv, op4, mat, npz, nastran_aero`` writes into ``<output_dir>/export/``:

* ``vtk``      legacy ASCII ``.vtk`` unstructured grids (ParaView / VisIt, no plug-in); a series (modes,
               reduced frequencies, animation frames, time steps) is numbered ``<name>_0000.vtk`` ... with a
               ``<name>.vtk.series`` index (ParaView >= 5.5; older versions group the numbered files);
* ``tecplot``  ASCII ``.dat`` finite-element zones (FEQUADRILATERAL / FETRIANGLE / FELINESEG), one zone per
               mode / reduced frequency / frame with ``SOLUTIONTIME`` and ``STRANDID``;
* ``unv``      I-DEAS universal file (Femap, Patran, Simcenter, test systems): one ``.unv`` per dataset, SI, values at
               nodes (dataset 55; :func:`flaap.io.unv.write_unv_fields`); ``modes_struct.unv`` can be read back as a
               structure file;
* ``op4``      Nastran OUTPUT4 ASCII matrices MHH, KHH, BHH, QHHnnn, QHGnnn (:mod:`flaap.io.op4`) + index;
* ``mat``      MATLAB ``matrices.mat`` (scipy.io.savemat): the same matrices, modal data, V-g-f tables and,
               for routes that fit / build one, the Roger RFA and the state-space model;
* ``npz``      ``matrices.npz`` with the same names;
* ``nastran_aero``  MSC Nastran SOL 145 aerodynamic bulk fragment (CAERO1, PAERO1, SPLINE1/2, SET1, AERO,
               MKAERO1, FLUTTER / FLFACT, EIGR).

Only data the route computed is exported: the launcher keeps the objects its writers already hold
(``Output.kept``, filled only when ``export`` is given) and :func:`run_exports` turns them into files after
the route returns.  What a route did not produce is skipped with a log line - no field is made up.

Conventions (as everywhere in FLAAP): x downstream, y right, z up, SI units; harmonic time dependence
``e^{i w t}`` (an animation frame at phase ``theta`` is ``Re(q e^{i theta})``); ``dCp`` positive for lift
(force along the box normal ``(0, -sin(gamma), cos(gamma))``); generalized forces ``f = q_dyn Q(k) eta``.
"""
from __future__ import annotations

import json
import shutil
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

FORMATS = ("vtk", "tecplot", "unv", "op4", "mat", "npz", "nastran_aero")
VISUAL = ("vtk", "tecplot", "unv")
MATRIX = ("op4", "mat", "npz")
NFRAMES = 24                 # frames of one cycle of a flutter mode
MAX_TIME_FRAMES = 120        # time histories are decimated to at most this many frames

# what each format can hold (content tags, see route_content)
_HOLDS = {"vtk": {"mesh", "modes", "cp", "flutter", "trim", "time", "tsd", "wake"},
          "tecplot": {"mesh", "modes", "cp", "flutter", "trim", "time", "tsd", "wake"},
          "unv": {"mesh", "modes", "cp", "flutter", "trim", "time", "tsd", "wake"},
          "op4": {"matrices", "gaf"},
          "mat": {"matrices", "gaf", "rfa", "modes", "vgf", "ss"},
          "npz": {"matrices", "gaf", "rfa", "modes", "vgf", "ss"},
          "nastran_aero": {"panels"}}
_TAG_TEXT = {"mesh": "aero mesh", "modes": "mode shapes", "cp": "pressures", "flutter": "flutter mode frames",
             "trim": "trim deformation", "time": "time-history frames", "tsd": "TSD surface pressures",
             "wake": "UVLM wake", "matrices": "MHH / KHH / BHH", "gaf": "QHH / QHG", "rfa": "RFA matrices",
             "vgf": "V-g-f tables", "ss": "state-space matrices", "panels": "CAERO1 panels and splines"}


def export_formats(value) -> list[str]:
    """Config value of ``export`` as a list of lower-case format names (``none`` / empty -> [])."""
    if value is None or value is False:
        return []
    items = value if isinstance(value, (list, tuple)) else str(value).replace(";", ",").split(",")
    res = []
    for x in items:
        s = str(x).strip().lower()
        if s in ("", "none", "false", "off", "no"):
            continue
        if s == "all":
            res.extend(f for f in FORMATS if f not in res)
        elif s not in res:
            res.append(s)
    return res


def route_content(model: str, mode: str | None = None, structure: str | None = None) -> set:
    """Content tags a route / mode can hand to the exporter (static table for the preflight warning; the
    exporter itself looks at what the run really kept)."""
    gaf = {"mesh", "modes", "matrices", "gaf", "panels"}
    if model == "modal":
        return {"modes", "matrices", "mesh", "panels"}
    if model == "aero":
        return {"mesh", "cp", "panels"}
    if model == "flutter":
        if mode == "gaf":
            return gaf | {"cp"}
        return gaf | {"cp", "flutter", "vgf"} | ({"ss", "rfa"} if mode in ("p", "all") else set())
    if model in ("gust", "maneuver"):
        return gaf | {"time", "ss", "rfa"}
    if model == "transient":                          # in_vacuo runs have no aero part (skipped at run time)
        return gaf | {"time", "ss", "rfa"}
    if model == "trim":
        return gaf | {"cp"} | ({"trim"} if mode != "divergence" else set())
    if model == "tsd":
        if mode == "steady":
            return {"tsd"}
        return gaf | {"tsd"} | ({"flutter", "vgf"} if mode == "flutter" else set())
    if model == "uvlm":
        if mode == "flutter":
            return gaf | {"cp", "flutter", "vgf"}
        return {"mesh", "panels"} | (set() if mode == "steady" else {"wake"})
    if model == "freeplay":
        c = {"matrices", "rfa"} | ({"ss"} if mode == "time" else set())
    elif model == "ase":
        c = {"matrices", "rfa", "ss"} | ({"vgf"} if mode == "flutter_suppression" else set())
    else:
        return set()
    if structure == "goland_flap":                    # the only non-linear / ASE plant with a 3-D model
        c |= {"mesh", "modes", "panels", "time"}
    return c


def check_export(value, model: str, mode: str | None = None, structure: str | None = None) -> list[tuple]:
    """Preflight of the ``export`` value: list of ``(code, 'error' | 'warning', message)``."""
    res = []
    fmts = export_formats(value)
    for f in fmts:
        if f not in FORMATS:
            res.append(("CFG-EXPORT-001", "error",
                        f"export: unknown format '{f}' (valid: {', '.join(FORMATS)}; 'all' for every format)"))
    have = route_content(model, mode, structure)
    what = f"model {model}" + (f" / mode {mode}" if mode else "")
    for f in fmts:
        if f not in FORMATS:
            continue
        hit = _HOLDS[f] & have
        if not hit:
            res.append(("CFG-EXPORT-002", "warning",
                        f"export {f}: {what} produces nothing this format holds "
                        f"({', '.join(_TAG_TEXT[t] for t in sorted(_HOLDS[f]))}); no {f} file will be written"))
        elif f == "op4" and "gaf" not in have:
            res.append(("CFG-EXPORT-002", "warning",
                        f"export op4: {what} computes no aerodynamic matrices; QHH / QHG are skipped "
                        "(MHH, KHH, BHH only)"))
        elif f in ("mat", "npz") and model == "flutter" and "ss" not in have and mode != "gaf":
            res.append(("CFG-EXPORT-002", "warning",
                        f"export {f}: {what} builds no time-domain model; the state-space matrices are skipped "
                        "(mode p writes them)"))
    return res


# ======================================================================================================
# grids and file writers
# ======================================================================================================
def _mode_label(i: int, name) -> str:
    """'mode 3' or 'mode 3 (flap)': the mode number plus its name when the name says more."""
    name = " ".join(str(name).split())
    return f"mode {i + 1}" if name.lower() in ("", f"mode {i + 1}", f"mode{i + 1}") else f"mode {i + 1} ({name})"


def _safe(name) -> str:
    s = "".join(ch if (ch.isalnum() and ch.isascii()) else "_" for ch in str(name)).strip("_")
    return s or "x"


@dataclass
class Grid:
    points: np.ndarray                                              # (P, 3)
    quads: np.ndarray = field(default_factory=lambda: np.zeros((0, 4), int))
    tris: np.ndarray = field(default_factory=lambda: np.zeros((0, 3), int))
    lines: np.ndarray = field(default_factory=lambda: np.zeros((0, 2), int))

    @property
    def ncell(self) -> int:
        """Cells in the order quads, tris, lines; one vertex cell per point when there is no connectivity."""
        n = len(self.quads) + len(self.tris) + len(self.lines)
        return n if n else len(self.points)


@dataclass
class Dataset:
    stem: str
    title: str
    grid: Grid
    steps: list                                    # [{"time": float, "label": str, "point": {}, "cell": {}}]
    point: dict = field(default_factory=dict)      # fields that are the same in every step
    cell: dict = field(default_factory=dict)
    time_name: str = "step"


def _vtk_fields(f, fields: dict, n: int):
    for name, a in fields.items():
        a = np.asarray(a)
        if a.shape[0] != n:
            raise ValueError(f"field {name}: {a.shape[0]} values for {n} entities")
        if a.ndim == 2 and a.shape[1] == 3:
            f.write(f"VECTORS {_safe(name)} double\n")
            np.savetxt(f, a, fmt="%.10g")
        elif np.issubdtype(a.dtype, np.integer):
            f.write(f"SCALARS {_safe(name)} int 1\nLOOKUP_TABLE default\n")
            np.savetxt(f, a.reshape(-1, 1), fmt="%d")
        else:
            f.write(f"SCALARS {_safe(name)} double 1\nLOOKUP_TABLE default\n")
            np.savetxt(f, a.reshape(-1, 1), fmt="%.10g")


def write_vtk(path, title: str, grid: Grid, point: dict | None = None, cell: dict | None = None) -> Path:
    """Legacy ASCII VTK unstructured grid (quads 9, triangles 5, lines 3, vertices 1)."""
    path = Path(path)
    P = np.asarray(grid.points, float)
    groups = [(grid.quads, 9), (grid.tris, 5), (grid.lines, 3)]
    if not any(len(c) for c, _ in groups):
        groups = [(np.arange(len(P)).reshape(-1, 1), 1)]
    ncell = sum(len(c) for c, _ in groups)
    size = sum(len(c) * (np.shape(c)[1] + 1) for c, _ in groups if len(c))
    with open(path, "w", encoding="ascii", errors="replace", newline="\n") as f:
        f.write("# vtk DataFile Version 3.0\n" + " ".join(str(title).split())[:250] + "\nASCII\n"
                "DATASET UNSTRUCTURED_GRID\n")
        f.write(f"POINTS {len(P)} double\n")
        np.savetxt(f, P, fmt="%.10g")
        f.write(f"CELLS {ncell} {size}\n")
        for c, _ in groups:
            if len(c):
                c = np.asarray(c, int)
                np.savetxt(f, np.column_stack([np.full(len(c), c.shape[1]), c]), fmt="%d")
        f.write(f"CELL_TYPES {ncell}\n")
        for c, t in groups:
            if len(c):
                f.write("\n".join([str(t)] * len(c)) + "\n")
        if point:
            f.write(f"POINT_DATA {len(P)}\n")
            _vtk_fields(f, point, len(P))
        if cell:
            f.write(f"CELL_DATA {ncell}\n")
            _vtk_fields(f, cell, ncell)
    return path


def write_vtk_series(path, names, times) -> Path:
    """``<name>.vtk.series`` index (JSON, ParaView file-series version 1.0)."""
    path = Path(path)
    doc = {"file-series-version": "1.0",
           "files": [{"name": str(n), "time": float(t)} for n, t in zip(names, times)]}
    path.write_text(json.dumps(doc, indent=1) + "\n", encoding="ascii")
    return path


def _tec_columns(fields: dict):
    """[(variable name, (n,) values, is_int)] with vectors split into _x, _y, _z."""
    cols = []
    for name, a in fields.items():
        a = np.asarray(a)
        if a.ndim == 2 and a.shape[1] == 3:
            cols += [(f"{_safe(name)}_{c}", a[:, i], False) for i, c in enumerate("xyz")]
        else:
            cols.append((_safe(name), a.ravel(), bool(np.issubdtype(a.dtype, np.integer))))
    return cols


def _tec_block(f, a, is_int=False):
    a = np.asarray(a).ravel()
    fmt = "%d" if is_int else "%.9E"
    n5 = a.size // 5 * 5
    if n5:
        np.savetxt(f, a[:n5].reshape(-1, 5), fmt=fmt)
    if a.size > n5:
        f.write(" ".join(fmt % x for x in a[n5:]) + "\n")


def write_tecplot(path, title: str, grid: Grid, zones: list, point: dict | None = None,
                  cell: dict | None = None) -> Path:
    """Tecplot ASCII file: one FE zone (per cell family) for every entry of ``zones``
    (``{"time", "label", "point", "cell"}``); ``point`` / ``cell`` fields are repeated in every zone.
    BLOCK packing, cell fields CELLCENTERED, ``STRANDID`` / ``SOLUTIONTIME`` when there are several steps."""
    path = Path(path)
    P = np.asarray(grid.points, float)
    nq, nt, nl = len(grid.quads), len(grid.tris), len(grid.lines)
    fam = []                                                        # (zonetype, connectivity, cell slice)
    if nq:
        conn = np.asarray(grid.quads, int)
        if nt:
            t = np.asarray(grid.tris, int)
            conn = np.vstack([conn, np.column_stack([t, t[:, 2]])])    # triangle = quad with a repeated node
        fam.append(("FEQUADRILATERAL", conn, slice(0, nq + nt)))
    elif nt:
        fam.append(("FETRIANGLE", np.asarray(grid.tris, int), slice(0, nt)))
    if nl:
        fam.append(("FELINESEG", np.asarray(grid.lines, int), slice(nq + nt, nq + nt + nl)))
    z0 = zones[0]
    pcols0 = _tec_columns({**(point or {}), **z0.get("point", {})})
    ccols0 = _tec_columns({**(cell or {}), **z0.get("cell", {})}) if fam else []
    names = ["X", "Y", "Z"] + [c[0] for c in pcols0] + [c[0] for c in ccols0]
    series = len(zones) > 1
    with open(path, "w", encoding="ascii", errors="replace", newline="\n") as f:
        f.write('TITLE = "%s"\n' % " ".join(str(title).replace('"', "'").split()))
        f.write("VARIABLES = " + " ".join(f'"{n}"' for n in names) + "\n")
        for z in zones:
            pcols = _tec_columns({**(point or {}), **z.get("point", {})})
            ccols = _tec_columns({**(cell or {}), **z.get("cell", {})}) if fam else []
            if [c[0] for c in pcols] != [c[0] for c in pcols0] or [c[0] for c in ccols] != [c[0] for c in ccols0]:
                raise ValueError("Tecplot zones of one file need the same variables")
            label = " ".join(str(z.get("label", "")).replace('"', "'").split())
            for s, (ztype, conn, sl) in enumerate(fam or [(None, None, None)]):
                head = f'ZONE T="{label}"'
                if ztype is None:
                    head += f", I={len(P)}, DATAPACKING=BLOCK"
                else:
                    head += f", NODES={len(P)}, ELEMENTS={len(conn)}, DATAPACKING=BLOCK, ZONETYPE={ztype}"
                    if ccols:
                        a = 4 + len(pcols)
                        head += f", VARLOCATION=([{a}-{a + len(ccols) - 1}]=CELLCENTERED)"
                if series:
                    head += f", STRANDID={s + 1}, SOLUTIONTIME={float(z.get('time', 0.0)):.9G}"
                f.write(head + "\n")
                for i in range(3):
                    _tec_block(f, P[:, i])
                for _, a, is_int in pcols:
                    _tec_block(f, a, is_int)
                if ztype is not None:
                    for _, a, is_int in ccols:
                        _tec_block(f, a[sl], is_int)
                    np.savetxt(f, conn + 1, fmt="%d")
    return path


def aero_grid(mesh) -> Grid:
    """Four points per box (corners inboard LE, outboard LE, outboard TE, inboard TE), one quad per box."""
    c = np.asarray(mesh.corners, float)
    return Grid(c.reshape(-1, 3), quads=np.arange(4 * len(c)).reshape(len(c), 4))


def body_grid(bp) -> Grid:
    """Four points per body panel, one quad per panel (panels do not share points)."""
    return Grid(np.asarray(bp.corners, float).reshape(-1, 3), quads=np.arange(4 * bp.n).reshape(bp.n, 4))


def body_corner_shapes(bp, bm):
    """``(nm, Nb, 4, 3)`` displacement of the panel corners: value at the centroid plus its x derivative times the
    distance along x, the two quantities the aerodynamics uses.  None without mode shapes."""
    if bm is None or np.shape(bm.d)[0] != bp.n:
        return None
    dx = np.asarray(bp.corners, float)[:, :, 0] - np.asarray(bp.centroid, float)[:, None, 0]           # (Nb, 4)
    d = np.asarray(bm.d, float)[:, None] + dx[:, :, None, None] * np.asarray(bm.dx, float)[:, None]    # (Nb, 4, 3, nm)
    return np.moveaxis(d, -1, 0)


def struct_grid(nodes, vis: dict | None) -> Grid:
    nodes = np.asarray(nodes, float)
    g = Grid(nodes)
    for key, att, nv in (("quads", "quads", 4), ("tris", "tris", 3), ("edges", "lines", 2)):
        c = (vis or {}).get(key)
        if c is None or len(c) == 0:
            continue
        c = np.asarray(c, int).reshape(-1, nv)
        c = c[np.all((c >= 0) & (c < len(nodes)), axis=1)]
        setattr(g, att, c)
    return g


def surface_grid(x, y):
    """Quad grid of a structured planform ``x (ns, nc)``, ``y (ns,)`` or ``(ns, nc)`` at z = 0; None when
    the arrays are not of that form."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 2 or min(x.shape) < 2:
        return None
    if y.ndim == 1 and y.size == x.shape[0]:
        y = np.repeat(y[:, None], x.shape[1], 1)
    if y.shape != x.shape:
        return None
    ns, nc = x.shape
    i, j = np.meshgrid(np.arange(ns - 1), np.arange(nc - 1), indexing="ij")
    n0 = (i * nc + j).ravel()
    quads = np.column_stack([n0, n0 + nc, n0 + nc + 1, n0 + 1])
    return Grid(np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)]), quads=quads)


# ======================================================================================================
# the exporter
# ======================================================================================================
class _Exporter:
    def __init__(self, out, values: dict, fmts: list[str]):
        self.out, self.v, self.fmts = out, values, fmts
        self.kept = getattr(out, "kept", None) or {}
        self.dir = Path(out.dir) / "export"
        self.nfiles, self.nbytes = 0, 0
        self.what = f"{values.get('model')}/{values.get('mode')}"

    # ------------------------------------------------------------------ helpers
    def log(self, msg):
        self.out.log("  export: " + msg)

    def skip(self, what, why):
        self.out.log(f"  export: skipped {what} - {why}")

    def reg(self, path: Path, title: str):
        self.out.file(f"export/{path.name}", "data", title)
        self.nfiles += 1
        try:
            self.nbytes += path.stat().st_size
        except OSError:
            pass

    def last(self, key):
        lst = self.kept.get(key)
        return lst[-1] if lst else None

    def contract(self, stem=None, kind=None):
        """Contract dictionaries the route wrote through ``Output.data`` (latest last)."""
        return [(s, d, t) for s, d, k, t in self.kept.get("data", [])
                if (stem is None or s == stem) and (kind is None or k == kind)]

    def prepare(self):
        if self.dir.is_dir():
            shutil.rmtree(self.dir, ignore_errors=True)
        self.dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------ sources
    def case(self):
        """The launcher Case of the run (structure + aero mesh + aero modes), or None."""
        g = self.last("gaf")
        return g[0] if g else self.last("case")

    def mesh(self):
        c = self.case()
        if c is not None and getattr(c, "mesh", None) is not None:
            return c.mesh
        m = self.last("mesh")
        return getattr(m, "mesh", None) if m is not None else None

    def aero_names(self, case, n):
        names = list(getattr(case.modes, "names", None) or [])
        if len(names) < n:
            names = list(case.names) + list(getattr(case, "controls", []) or [])
        names += [f"mode{i + 1}" for i in range(len(names), n)]
        return names[:n]

    def eta_by_name(self, case, get, n):
        """(…, n) modal coordinates in aero-mode order; rigid-body coordinates are zero (as in the
        launcher's own deformation figures): ``get(name)`` returns the coordinate or None."""
        from ..launcher import response as R
        names = self.aero_names(case, n)
        cols, hit = [], 0
        rigid = R.rigid_mask(case)
        for i, nm in enumerate(names):
            x = get(nm)
            if x is not None and not (i < len(rigid) and rigid[i]):
                hit += 1
            cols.append(None if (x is None or (i < len(rigid) and rigid[i])) else np.asarray(x, float))
        if not hit:
            return None
        ref = next(c for c in cols if c is not None)
        return np.stack([np.zeros_like(ref) if c is None else c for c in cols], axis=-1)

    # ------------------------------------------------------------------ visual datasets
    def datasets(self) -> list[Dataset]:
        from ..launcher import response as R
        from ..launcher import runner as RN
        ds: list[Dataset] = []
        case, mesh = self.case(), self.mesh()
        ag = aero_grid(mesh) if mesh is not None else None

        # ---- aero model (PLTAERO)
        if mesh is None:
            self.skip("aero mesh", f"{self.what} built no aerodynamic boxes")
        else:
            N = len(mesh.corners)
            cells = {"box_id": np.arange(1, N + 1), "surface_id": np.asarray(mesh.surface_id, int),
                     "area": np.asarray(mesh.area, float), "normal": np.asarray(mesh.normal, float)}
            js = getattr(mesh, "jig_slope", None)
            if js is not None and np.shape(js) == (N,) and np.any(js):     # jig shape: slope [deg] along the normal
                cells["jig_slope_deg"] = np.degrees(np.asarray(js, float))
            ds.append(Dataset("aero_mesh", "aerodynamic boxes", ag, [{"time": 0.0, "label": "aero mesh"}],
                              cell=cells))
        bz, wb = self.bodies(case), self.last("steady_bodies")          # wb: aero steady (panels, Cp per rad of alpha)
        if bz is None and wb is not None:
            bz = {"bodies": wb[0]}
        if bz is not None:
            bp = bz["bodies"]
            ds.append(Dataset("aero_bodies", "body panels", body_grid(bp), [{"time": 0.0, "label": "body panels"}],
                              cell={"panel_id": np.arange(1, bp.n + 1), "body_id": np.asarray(bp.body_id, int) + 1,
                                    "area": np.asarray(bp.area, float), "normal": np.asarray(bp.normal, float)}))
        B = None if bz is None else body_corner_shapes(bz["bodies"], bz.get("body_modes"))   # (nm, Nb, 4, 3)

        # ---- mode shapes (PLTMODE)
        D = h = None
        if case is None or getattr(case, "modal", None) is None:
            self.skip("mode shapes", f"{self.what} wrote no modal model")
        else:
            nodes, shapes, f, gm, labels = RN._modal_arrays(case.modal)
            shapes = np.asarray(shapes, float)
            sg = struct_grid(nodes, getattr(case, "struct_vis", None))
            ids = getattr(case.modal, "node_ids", None)
            ids = np.arange(1, len(sg.points) + 1) if ids is None else np.asarray(ids, int)
            steps = [{"time": float(i + 1), "label": f"{_mode_label(i, labels[i])} f = {f[i]:.6g} Hz",
                      "freq_hz": float(f[i]), "gen_mass": float(gm[i]),
                      "point": {"displacement": shapes[:, :3, i], "rotation": shapes[:, 3:6, i]}}
                     for i in range(shapes.shape[2])]
            ds.append(Dataset("modes_struct", "mode shapes on the structural mesh", sg, steps,
                              point={"node_id": ids}, time_name="mode"))
            if mesh is not None and getattr(case, "modes", None) is not None:
                try:
                    h = RN.aero_corner_shapes(case)                       # (nm, N, 4)
                    D = R.display_shapes(case)                            # (nm, N, 4, 3)
                except Exception as e:                                    # noqa: BLE001
                    self.skip("mode shapes on the aero mesh", f"{type(e).__name__}: {e}")
                    D = h = None
            if D is not None:
                names = self.aero_names(case, D.shape[0])
                steps = [{"time": float(i + 1), "freq_hz": float(f[i]) if i < len(f) else 0.0,
                          "label": _mode_label(i, names[i])
                          + (f" f = {f[i]:.6g} Hz" if i < len(f) else ""),
                          "point": {"displacement": D[i].reshape(-1, 3), "h": h[i].ravel()}}
                         for i in range(D.shape[0])]
                ds.append(Dataset("modes_aero", "mode shapes splined to the aero boxes", ag, steps, time_name="mode"))
                if B is not None:
                    ds.append(Dataset("modes_bodies", "mode shapes on the body panels", body_grid(bz["bodies"]),
                                      [{**{k: s[k] for k in ("time", "freq_hz", "label")},
                                        "point": {"displacement": B[i].reshape(-1, 3)}}
                                       for i, s in enumerate(steps[:B.shape[0]])], time_name="mode"))

        # ---- pressures (PLTCP)
        cps = self.cp_sources(mesh)
        for stem, title, ks, fields in cps:
            steps = [{"time": float(k), "label": f"k = {k:.6g}", "cell": fields[ik]} for ik, k in enumerate(ks)]
            ds.append(Dataset(stem, title, ag, steps, time_name="k"))
        if not cps:
            self.skip("box pressures", f"{self.what} kept no dCp on the aero boxes")
        cb = self.body_pressures(case, bz)
        if cb is not None:
            ks, fields = cb
            ds.append(Dataset("cp_bodies", "pressure coefficient of the body panels", body_grid(bz["bodies"]),
                              [{"time": float(k), "label": f"k = {k:.6g}", "cell": fields[ik]}
                               for ik, k in enumerate(ks)], time_name="k"))

        # ---- flutter mode (PLTFLUT)
        fl = self.kept.get("flutter", [])
        if not fl:
            self.skip("flutter mode frames", f"{self.what} has no flutter solution")
        for key, title, r, modes, fcase in fl:
            c = r.critical()
            m = None if c is None else next((m for m in modes if m["point"] == r.points.index(c)), None)
            if c is None or m is None:
                self.skip(f"flutter mode frames ({key})", "no flutter / divergence point" if c is None else
                          "the eigenvector at the critical point is not available")
                continue
            if fcase is None or getattr(fcase, "modal", None) is None:
                self.skip(f"flutter mode frames ({key})", "this plant has no 3-D model")
                continue
            q = np.asarray(m["_q"], complex)
            th = 2 * np.pi * np.arange(NFRAMES) / NFRAMES
            eta = np.real(q[None, :] * np.exp(1j * th)[:, None])                 # Re(q e^{i theta})
            lab = [f"{c.kind} mode V = {c.velocity:.6g} m/s f = {c.freq_hz:.6g} Hz phase {np.degrees(t):.0f} deg"
                   for t in th]
            nodes, shapes, *_ = RN._modal_arrays(fcase.modal)
            shapes = np.asarray(shapes, float)
            ns = min(shapes.shape[2], q.size)
            u = np.einsum("tm,ncm->tnc", eta[:, :ns], shapes[:, :, :ns])        # (nt, Nn, 6)
            ds.append(Dataset(f"flutter_mode_{_safe(key)}_struct", f"{title}: {c.kind} mode, structural mesh",
                              struct_grid(nodes, getattr(fcase, "struct_vis", None)),
                              [{"time": j / NFRAMES, "label": lab[j],
                                "point": {"displacement": u[j][:, :3], "rotation": u[j][:, 3:6]}}
                               for j in range(NFRAMES)], time_name="cycle"))
            if getattr(fcase, "mesh", None) is not None and getattr(fcase, "modes", None) is not None:
                try:
                    hf, Df = RN.aero_corner_shapes(fcase), R.display_shapes(fcase)
                    na = min(Df.shape[0], q.size)
                    d = np.tensordot(eta[:, :na], Df[:na], axes=([1], [0]))       # (nt, N, 4, 3)
                    w = np.tensordot(eta[:, :na], hf[:na], axes=([1], [0]))       # (nt, N, 4)
                    ds.append(Dataset(f"flutter_mode_{_safe(key)}_aero", f"{title}: {c.kind} mode, aero boxes",
                                      aero_grid(fcase.mesh),
                                      [{"time": j / NFRAMES, "label": lab[j],
                                        "point": {"displacement": d[j].reshape(-1, 3), "h": w[j].ravel()}}
                                       for j in range(NFRAMES)], time_name="cycle"))
                except Exception as e:                                    # noqa: BLE001
                    self.skip(f"flutter mode frames on the aero mesh ({key})", f"{type(e).__name__}: {e}")
            fz = self.bodies(fcase)
            fb = None if fz is None else body_corner_shapes(fz["bodies"], fz.get("body_modes"))
            if fb is not None:
                na = min(fb.shape[0], q.size)
                d = np.tensordot(eta[:, :na], fb[:na], axes=([1], [0]))
                ds.append(Dataset(f"flutter_mode_{_safe(key)}_bodies", f"{title}: {c.kind} mode, body panels",
                                  body_grid(fz["bodies"]),
                                  [{"time": j / NFRAMES, "label": lab[j], "point": {"displacement": d[j].reshape(-1, 3)}}
                                   for j in range(NFRAMES)], time_name="cycle"))

        # ---- trim (PLTTRIM)
        state = next(((k, self.out.summary[k]) for k in ("trim_state", "response_state", "load_state")
                      if isinstance(self.out.summary.get(k), dict)), None)
        if self.v.get("model") == "trim" and state is None:
            self.skip("trim deformation", "this trim mode reports no trimmed state")
        if state is not None and D is not None:
            eta = self.eta_by_name(case, lambda n: state[1].get(n), D.shape[0])
            if eta is None:
                self.skip("trim deformation", f"{state[0]} holds no elastic or control coordinate of the aero modes")
            else:
                pt = {"displacement": np.tensordot(eta, D, axes=([0], [0])).reshape(-1, 3),
                      "h": np.tensordot(eta, h, axes=([0], [0])).ravel()}
                cell = dict(cps[-1][3][0]) if cps else {}
                sm = self.out.summary
                qd = sm.get("q", (sm.get("response") or {}).get("q") if isinstance(sm.get("response"), dict) else None)
                if not isinstance(qd, (int, float)) and all(isinstance(sm.get(k), (int, float))
                                                            for k in ("velocity", "density")):
                    qd = 0.5 * float(sm["density"]) * float(sm["velocity"]) ** 2
                key = next((k for k in ("dcp_trim", "dcp_flexible", "dcp_load_case") if k in cell), None)
                if key is not None and isinstance(qd, (int, float)):
                    load = float(qd) * cell[key] * np.asarray(mesh.area, float)       # box load [N] = q dCp A n
                    cell["force"] = load[:, None] * np.asarray(mesh.normal, float)
                ds.append(Dataset("trim", f"trimmed state ({state[0]}): elastic deformation, control deflection, dCp",
                                  ag, [{"time": 0.0, "label": "trim", "point": pt, "cell": cell}]))
        kb = self.last("trim_bodies")                       # (body panels, Cp, q) of the trimmed state
        if kb is not None:
            bp, cpb, qd = kb
            step = {"time": 0.0, "label": "trim",
                    "cell": {"cp_trim": np.asarray(cpb, float),
                             "force": -(float(qd) * np.asarray(cpb, float) * bp.area)[:, None] * bp.normal}}
            eta = None if state is None or B is None else self.eta_by_name(case, lambda n: state[1].get(n), B.shape[0])
            if eta is not None:
                step["point"] = {"displacement": np.tensordot(eta, B, axes=([0], [0])).reshape(-1, 3)}
            ds.append(Dataset("trim_bodies", "trimmed state: pressure and force of the body panels", body_grid(bp), [step]))

        # ---- time histories (PLTTIME)
        ths = [(f"timehist_{name}", {"t": t, "series": series}, title)
               for name, t, series, title in self.kept.get("timehist", [])]
        if self.v.get("model") in ("gust", "maneuver", "freeplay") and not ths:
            self.skip("time-history frames", f"{self.what} wrote no time history")
        for stem, data, title in ths:
            ser = data.get("series", {})
            if not any(str(k).startswith("eta:") for k in ser):
                self.skip(f"time-history frames ({stem})", "the history holds no modal coordinates (eta:<mode>)")
                continue
            if case is None or getattr(case, "modal", None) is None:
                self.skip(f"time-history frames ({stem})", "no modal model in this run")
                continue
            eta = self.eta_by_name(case, lambda n: ser.get(f"eta:{n}"),
                                   D.shape[0] if D is not None else len(case.names))
            if eta is None:
                self.skip(f"time-history frames ({stem})", "no elastic or control coordinate among the outputs")
                continue
            t = np.asarray(data["t"], float)
            step = max(1, -(-t.size // MAX_TIME_FRAMES))
            idx = np.arange(0, t.size, step)
            if step > 1:
                self.log(f"{stem}: {idx.size} of {t.size} time steps exported (every {step}-th step)")
            if D is None:
                self.skip(f"time-history frames on the aero mesh ({stem})", "no aero mesh in this run")
            else:
                d = np.tensordot(eta[idx], D, axes=([1], [0]))                # (nf, N, 4, 3)
                w = np.tensordot(eta[idx], h, axes=([1], [0]))
                ds.append(Dataset(f"{_safe(stem)}_aero", f"{title}: deformation of the aero boxes", ag,
                                  [{"time": float(t[i]), "label": f"t = {t[i]:.6g} s",
                                    "point": {"displacement": d[j].reshape(-1, 3), "h": w[j].ravel()}}
                                   for j, i in enumerate(idx)], time_name="t"))
            if B is not None and B.shape[0] <= eta.shape[1]:
                d = np.tensordot(eta[idx][:, :B.shape[0]], B, axes=([1], [0]))
                ds.append(Dataset(f"{_safe(stem)}_bodies", f"{title}: deformation of the body panels",
                                  body_grid(bz["bodies"]),
                                  [{"time": float(t[i]), "label": f"t = {t[i]:.6g} s",
                                    "point": {"displacement": d[j].reshape(-1, 3)}}
                                   for j, i in enumerate(idx)], time_name="t"))
            nodes, shapes, *_ = RN._modal_arrays(case.modal)
            shapes = np.asarray(shapes, float)
            ns = min(shapes.shape[2], len(case.names), eta.shape[1])
            u = np.einsum("tm,ncm->tnc", eta[idx][:, :ns], shapes[:, :, :ns])
            ds.append(Dataset(f"{_safe(stem)}_struct", f"{title}: deformation of the structural mesh",
                              struct_grid(nodes, getattr(case, "struct_vis", None)),
                              [{"time": float(t[i]), "label": f"t = {t[i]:.6g} s",
                                "point": {"displacement": u[j][:, :3], "rotation": u[j][:, 3:6]}}
                               for j, i in enumerate(idx)], time_name="t"))

        ds += self.tsd_datasets()
        ds += self.wake_datasets()
        if self.contract("vlm_steady"):
            self.skip("VLM pressures", "uvlm steady reports coefficients and span loads only (no per-panel pressure kept)")
        return ds

    @staticmethod
    def bodies(case):
        """Body data of a wing-body case (``bodies`` panels, ``body_modes``), or None."""
        z = (getattr(case, "extra", None) or {}).get("zona6") if case is not None else None
        return z if z and getattr(z.get("bodies"), "n", 0) else None

    def body_pressures(self, case, bz):
        """``(k values, [cell fields per k])`` of the pressures on the body panels (Cp, positive outward), or None."""
        wb = self.last("steady_bodies")
        if wb is not None:
            return np.zeros(1), [{"cp_alpha": np.asarray(wb[1], float)}]
        zm = None if bz is None else case.extra.get("zona6_model")
        cp = None if zm is None else getattr(zm, "body_cp", None)
        if cp is None:
            return None
        cp, g = np.asarray(cp), self.last("gaf")
        ks = next((np.asarray(t.k, float) for t in (g or ()) if hasattr(t, "k") and hasattr(t, "Q")), None)
        if ks is None or ks.size != cp.shape[0] or cp.shape[1] != bz["bodies"].n:
            self.skip("body pressures", "the body pressures kept do not belong to the last GAF table")
            return None
        names, cpg = self.aero_names(case, cp.shape[2]), getattr(zm, "body_cpg", None)
        steady = ks.size == 1 and ks[0] == 0 and not np.any(np.imag(cp))
        fields = []
        for ik in range(ks.size):
            cols = [(nm, cp[ik, :, j]) for j, nm in enumerate(names)]
            if cpg is not None and not steady:
                cols.append(("gust", np.asarray(cpg)[ik]))
            fd = {}
            for nm, c in cols:
                if steady:
                    fd[f"cp_{_safe(nm)}"] = np.real(c).astype(float)
                else:
                    fd[f"cp_re_{_safe(nm)}"] = np.real(c).astype(float)
                    fd[f"cp_im_{_safe(nm)}"] = np.imag(c).astype(float)
            fields.append(fd)
        return ks, fields

    def cp_sources(self, mesh):
        """[(stem, title, k values, [cell fields per k])] of the pressures on the aero boxes."""
        res = []
        if mesh is None:
            return res
        N = len(mesh.corners)
        full = list(self.kept.get("cp", []))            # GAF tables handed to write_cp (full precision)
        tabs = []
        for _, d, title in self.contract("cp"):         # every pressure table of the run, in the order written
            names, ks = [str(n) for n in d["modes"]], np.asarray(d["k"], float)
            hit = next((i for i, (tab, t) in enumerate(full) if t == title and np.asarray(tab.cp).shape[0] == ks.size
                        and np.asarray(tab.cp).shape[2] + (tab.cpg is not None) == len(names)), None)
            if hit is not None:
                tab, _ = full.pop(hit)
                tabs.append((list(tab.names), ks, np.asarray(tab.cp), tab.cpg, title))
            else:                                       # written by the route itself (trim static): cp.txt values
                re, im = np.asarray(d["re"], float), np.asarray(d["im"], float)       # (nk, nm, N)
                tabs.append((names, ks, np.transpose(re + 1j * im, (0, 2, 1)), None,
                             title + " (values of cp.txt, 5 significant digits)"))
        for n, (names, ks, cp, cpg, title) in enumerate(tabs):
            if cp.ndim != 3 or cp.shape[1] != N:
                self.skip(f"pressures '{title}'", f"{cp.shape[1] if cp.ndim == 3 else '?'} values for {N} boxes")
                continue
            steady = ks.size == 1 and ks[0] == 0 and not np.any(np.imag(cp))
            fields = []
            for ik in range(ks.size):
                fd = {}
                cols = [(names[j] if j < len(names) else f"mode{j + 1}", cp[ik, :, j]) for j in range(cp.shape[2])]
                if cpg is not None:
                    cols.append(("gust", np.asarray(cpg)[ik]))
                for nm, c in cols:
                    if steady:
                        fd[f"dcp_{_safe(nm)}"] = np.real(c).astype(float)
                    else:
                        fd[f"dcp_re_{_safe(nm)}"] = np.real(c).astype(float)
                        fd[f"dcp_im_{_safe(nm)}"] = np.imag(c).astype(float)
                fields.append(fd)
            res.append(("cp" if n == len(tabs) - 1 else f"cp_{n + 1}", title, ks, fields))   # cp = what cp.txt holds
        return res

    def tsd_datasets(self):
        ds = []
        for stem, d, title in self.contract("tsd_steady"):
            g = surface_grid(d.get("x", []), d.get("y", []))
            pt = {}
            for key in ("cp", "cp_lower"):
                a = np.asarray(d.get(key, []), float)
                if g is not None and a.size == len(g.points):
                    pt[key] = a.ravel()
            if g is None or not pt:
                self.skip("TSD steady surface pressure", "x / y / cp of tsd_steady.txt are not a structured wing grid")
                continue
            ds.append(Dataset(_safe(stem), title + " (TSD wing grid, z = 0)", g,
                              [{"time": 0.0, "label": "TSD steady Cp", "point": pt}]))
        f = Path(self.out.dir) / "tsd_unsteady.npz"
        if f.is_file() and any(a.get("file") == "tsd_unsteady.npz" for a in self.out.artifacts):
            try:
                z = np.load(f)
                g = surface_grid(z["x"], z["y"])
                cp, ks, names = np.asarray(z["cp"]), np.asarray(z["k"], float), [str(n) for n in z["names"]]
                if g is None or cp.ndim != 3 or cp.shape[1] != len(g.points):
                    raise ValueError("x / y / cp are not a structured wing grid")
                steps = []
                for ik, k in enumerate(ks):
                    pt = {}
                    for j in range(cp.shape[2]):
                        nm = _safe(names[j] if j < len(names) else f"mode{j + 1}")
                        pt[f"cp_re_{nm}"], pt[f"cp_im_{nm}"] = cp[ik, :, j].real.copy(), cp[ik, :, j].imag.copy()
                    steps.append({"time": float(k), "label": f"k = {k:.6g}", "point": pt})
                ds.append(Dataset("tsd_unsteady", "TSD unsteady pressures per mode (tsd_unsteady.npz, TSD wing grid)",
                                  g, steps, time_name="k"))
            except Exception as e:                                        # noqa: BLE001
                self.skip("TSD unsteady surface pressures", f"{type(e).__name__}: {e}")
        return ds

    def wake_datasets(self):
        ds = []
        for stem, d, title in self.contract("uvlm_wake"):
            pts, quads, sid = [], [], []
            n0 = 0
            for i, shp in enumerate(d.get("shape", [])):
                W = np.asarray(d.get(f"surface{i + 1}", []), float).reshape(-1, 3)
                a, b = int(shp[0]), int(shp[1])
                if W.shape[0] != a * b or a < 2 or b < 2:
                    continue
                ii, jj = np.meshgrid(np.arange(a - 1), np.arange(b - 1), indexing="ij")
                k0 = n0 + (ii * b + jj).ravel()
                quads.append(np.column_stack([k0, k0 + b, k0 + b + 1, k0 + 1]))
                sid.append(np.full(k0.size, i, int))
                pts.append(W)
                n0 += W.shape[0]
            if not pts:
                self.skip("UVLM wake", "uvlm_wake.txt holds no wake grid")
                continue
            ds.append(Dataset("uvlm_wake", title, Grid(np.vstack(pts), quads=np.vstack(quads)),
                              [{"time": 0.0, "label": "wake at t_end"}], cell={"surface_id": np.concatenate(sid)}))
        return ds

    def write_visual(self, ds: list[Dataset]):
        for d in ds:
            multi = len(d.steps) > 1
            if "vtk" in self.fmts:
                names = []
                for i, s in enumerate(d.steps):
                    p = self.dir / (f"{d.stem}_{i:04d}.vtk" if multi else f"{d.stem}.vtk")
                    write_vtk(p, f"FLAAP {d.title}; {s.get('label', '')}", d.grid,
                              {**d.point, **s.get("point", {})}, {**d.cell, **s.get("cell", {})})
                    names.append(p.name)
                    self.reg(p, f"VTK: {d.title}" + (f" ({s.get('label', '')})" if multi else ""))
                if multi:
                    p = write_vtk_series(self.dir / f"{d.stem}.vtk.series", names, [s["time"] for s in d.steps])
                    self.reg(p, f"VTK series index ({d.time_name}): {d.title}")
            if "tecplot" in self.fmts:
                p = write_tecplot(self.dir / f"{d.stem}.dat", f"FLAAP {d.title}", d.grid, d.steps, d.point, d.cell)
                self.reg(p, f"Tecplot: {d.title}" + (f" ({len(d.steps)} zones, {d.time_name})" if multi else ""))
            if "unv" in self.fmts:
                from .unv import write_unv_fields
                g, sid = d.grid, d.cell.get("surface_id")
                p = self.dir / f"{d.stem}.unv"
                write_unv_fields(p, f"FLAAP {d.title}", g.points,
                                 [{**s, "point": {**d.point, **s.get("point", {})}, "cell": {**d.cell, **s.get("cell", {})}}
                                  for s in d.steps], quads=g.quads, tris=g.tris, lines=g.lines,
                                 node_ids=d.point.get("node_id"),
                                 prop=None if sid is None else np.asarray(sid, int) + 1, time_name=d.time_name)
                self.reg(p, f"Universal file: {d.title}" + (f" ({len(d.steps)} steps, {d.time_name})" if multi else ""))

    # ------------------------------------------------------------------ matrices
    def matrices(self):
        """(dictionary of named arrays for mat / npz, OP4 matrix list, OP4 index records)."""
        from ..launcher import runner as RN
        from ..launcher.builder import density
        d, op4, idx = {}, [], []
        v = self.v
        gaf, case = self.last("gaf"), self.case()
        if len(self.kept.get("gaf", [])) > 1:
            self.log(f"{len(self.kept['gaf'])} GAF tables in this run: the last one is exported")
        ase, fp, sysm = self.last("ase"), self.last("freeplay"), self.last("system")
        plant = ase[2] if ase else fp[0].system if fp else sysm

        # ---- structural matrices
        M = K = C = None
        names = []
        try:
            if gaf is not None or plant is None:
                if case is not None:
                    M, K, C, names = np.asarray(case.M, float), np.asarray(case.K, float), \
                        np.asarray(case.C(), float), list(case.names)
            else:
                M, K, C = plant.M, plant.K, plant.C
                names = list(plant.names)[:plant.ns]
        except Exception as e:                                            # noqa: BLE001
            self.skip("MHH / KHH / BHH", f"{type(e).__name__}: {e}")
            M = None
        if M is None:
            self.skip("MHH / KHH / BHH", f"{self.what} has no generalized structural matrices")
        else:
            d.update(MHH=M, KHH=K, BHH=C, mode_names=names)
            for nm, a in (("MHH", M), ("KHH", K), ("BHH", C)):
                op4.append((nm, a))
                idx.append({"name": nm, "rows": a.shape[0], "cols": a.shape[1], "type": "real", "k": None})

        # ---- generalized aerodynamic forces
        tab = gaf[1] if gaf else None
        if tab is None:
            self.skip("QHH / QHG", f"{self.what} computed no GAF table")
        else:
            Q = np.asarray(tab.Q, complex)
            d.update(k=np.asarray(tab.k, float), QHH=Q, mach=float(tab.mach), bref=float(tab.bref),
                     gaf_names=list(tab.names))
            wide = Q.shape[0] > 999
            for ik, k in enumerate(tab.k):
                nm = f"Q{ik + 1:07d}" if wide else f"QHH{ik + 1:03d}"
                op4.append((nm, Q[ik]))
                idx.append({"name": nm, "rows": Q.shape[1], "cols": Q.shape[2], "type": "complex", "k": float(k)})
            if tab.Qg is not None:
                Qg = np.asarray(tab.Qg, complex)
                d["QHG"] = Qg
                for ik, k in enumerate(tab.k):
                    nm = f"G{ik + 1:07d}" if wide else f"QHG{ik + 1:03d}"
                    op4.append((nm, Qg[ik][:, None]))
                    idx.append({"name": nm, "rows": Qg.shape[1], "cols": 1, "type": "complex", "k": float(k)})
            else:
                self.skip("QHG", "the GAF table has no gust column")

        # ---- Roger RFA
        rfa = getattr(plant, "rfa", None)             # only the fit the route itself made (never one for the export)
        if rfa is not None:
            A = np.asarray(rfa.A)
            d.update(rfa_A=A, rfa_A0=A[0], rfa_A1=A[1], rfa_A2=A[2], rfa_lag=A[3:], rfa_beta=np.asarray(rfa.beta, float),
                     rfa_fit_error=float(getattr(rfa, "fit_error", np.nan)), rfa_bref=float(rfa.bref),
                     rfa_mach=float(rfa.mach), rfa_names=list(rfa.names))
            if rfa.Ag is not None:
                d["rfa_Ag"] = np.asarray(rfa.Ag)
            if getattr(rfa, "beta_g", None) is not None:          # gust column on its own lags (the state space's)
                d["rfa_beta_gust"] = np.asarray(rfa.beta_g, float)
                d["rfa_Ag_gust"] = np.asarray(rfa.Ag_g)
        else:
            self.skip("RFA matrices", f"{self.what} fitted no rational function approximation "
                      "(flutter p / all, gust, maneuver, transient, ase and freeplay do)")

        # ---- modal data
        mc = self.last("case")
        if mc is not None and getattr(mc, "modal", None) is not None:
            nodes, shapes, f, gm, labels = RN._modal_arrays(mc.modal)
            d.update(modal_freq_hz=np.asarray(f, float), modal_gen_mass=np.asarray(gm, float),
                     modal_nodes=np.asarray(nodes, float), modal_shapes=np.asarray(shapes, float),
                     modal_labels=[str(x) for x in labels])
            ids = getattr(mc.modal, "node_ids", None)
            if ids is not None:
                d["modal_node_ids"] = np.asarray(ids, int)
        else:
            self.skip("modal data", f"{self.what} wrote no modal model")

        # ---- V-g-f tables
        fl = self.kept.get("flutter", [])
        if not fl:
            self.skip("V-g-f tables", f"{self.what} has no flutter solution")
        for key, title, r, modes, _ in fl:
            p = f"flutter_{_safe(key)[:10]}_"
            d.update({p + "V": np.asarray(r.V, float), p + "freq_hz": np.asarray(r.freq, float),
                      p + "g": np.asarray(r.g, float), p + "k": np.asarray(r.k, float), p + "names": list(r.names),
                      p + "density": np.asarray(r.density, float), p + "bref": float(r.bref), p + "title": str(title),
                      p + "pt_velocity": np.array([q.velocity for q in r.points], float),
                      p + "pt_freq_hz": np.array([q.freq_hz for q in r.points], float),
                      p + "pt_branch": np.array([q.branch for q in r.points], int),
                      p + "pt_kind": [str(q.kind) for q in r.points]})
            c = r.critical()
            if c is not None:
                d.update({p + "crit_velocity": float(c.velocity), p + "crit_freq_hz": float(c.freq_hz),
                          p + "crit_kind": str(c.kind)})
                m = next((m for m in modes if m["point"] == r.points.index(c)), None)
                if m is not None:
                    d[p + "crit_mode"] = np.asarray(m["_q"], complex)      # eigenvector, largest component 1

        # ---- state space
        try:
            self.state_space(d, sysm, ase, fp, fl, density)
        except Exception as e:                                            # noqa: BLE001
            self.skip("state-space matrices", f"{type(e).__name__}: {e}")
        return d, op4, idx

    def _put_ss(self, d, p, ss, V, rho, plant, source):
        d.update({p + "A": ss.A, p + "B": ss.B, p + "C": ss.C, p + "D": ss.D, p + "states": list(ss.states),
                  p + "inputs": list(ss.inputs), p + "outputs": list(ss.outputs), p + "velocity": float(V),
                  p + "density": float(rho), p + "q": 0.5 * float(rho) * float(V) ** 2,
                  p + "mach": float(plant.rfa.mach), p + "bref": float(plant.rfa.bref), p + "source": source})

    def state_space(self, d, sysm, ase, fp, fl, density):
        v = self.v
        tr = self.last("transient")
        if tr is not None:                         # route transient: its own model (inputs = loads, releases)
            vac = bool(tr.vacuum)
            V, rho = (0.0, 0.0) if vac else (tr.V, tr.rho)
            for j, t in enumerate(tr.phase_times()):
                p = "ss_" if j == 0 else f"ss_phase{j + 1}_"
                self._put_ss(d, p, tr.state_space(t), V, rho, tr,
                             ("transient model in vacuo" if vac else "transient aeroelastic model at the config "
                              "velocity") + f", phase from t = {t:g} s (inputs: applied loads / store weight releases"
                             + (", nl:<element> = what a nonlinear element adds to its nominal spring)" if tr.elements else ")"))
                d[p + "t_start"] = float(t)
            return
        if ase is not None:
            model, Kc, plant, rho, av = ase
            V = float(av["velocity"])
            self._put_ss(d, "ss_", model.plant(V), V, rho, plant, "ASE open-loop plant (actuators + aeroelastic "
                         "system + sensors) at the config velocity")
            if Kc is not None:
                self._put_ss(d, "ss_cl_", model.closed_loop(V, Kc), V, rho, plant, "ASE closed loop at the config velocity")
        elif fp is not None:
            m, rho, fv = fp
            if "velocity" not in fv:
                self.skip("state-space matrices", "freeplay modes without a single speed (velocity) build no model at one point")
                return
            V = float(fv["velocity"])
            lin = m.linear(V, rho)
            self._put_ss(d, "ss_", lin["ss"], V, rho, m.system, "freeplay plant with the linear hinge spring K_lin")
            d.update(ss_A_free=lin["A_free"], ss_bh=lin["bh"], ss_c=lin["c"], ss_K_lin=float(m.K_lin))
        elif sysm is not None:
            rho = density(v)
            rp = next((r for key, _, r, _, _ in fl if key == "p"), None)
            if v.get("model") == "flutter" or (rp is not None and "velocity" not in v):
                if rp is None:
                    self.skip("state-space matrices", "no p-method solution")
                    return
                Vg = np.asarray(rp.V, float)[:, 0]
                c = rp.critical()
                i = int(np.argmin(np.abs(Vg - c.velocity))) if c is not None and np.isfinite(c.velocity) else Vg.size - 1
                ss = sysm.state_space(float(Vg[i]), rho, gust=False, outputs=False)
                self._put_ss(d, "ss_", ss, Vg[i], rho, sysm, "p-method state matrix at the sweep speed nearest the "
                             "critical point" if c is not None else "p-method state matrix at the last sweep speed")
                d["ss_flutter_index"] = i                                  # row of flutter_p_V / _freq_hz / _g
            elif "velocity" in v:
                V = float(v["velocity"])
                self._put_ss(d, "ss_", sysm.state_space(V, rho), V, rho, sysm,
                             f"{v.get('model')} time-domain model at the config velocity")
            else:
                self.skip("state-space matrices", "no speed (velocity) for the time-domain model")
        else:
            self.skip("state-space matrices", f"{self.what} builds no time-domain model")

    def write_matrices(self):
        from .results_txt import write_result
        d, op4, idx = self.matrices()
        if "op4" in self.fmts:
            if not op4:
                self.skip("matrices.op4", "no matrix to write")
            else:
                from .op4 import write_op4
                p = write_op4(self.dir / "matrices.op4", op4)
                self.reg(p, f"Nastran OUTPUT4 (ASCII, dense, double precision): {len(op4)} matrices")
                p = self.dir / "matrices_op4_index.txt"
                write_result(p, "export_index", {
                    "file": "matrices.op4", "format": "OUTPUT4 ASCII, non-sparse (BIGMAT = FALSE), 1P,3E23.16",
                    "mach": d.get("mach"), "bref": d.get("bref"), "mode_names": d.get("mode_names", []),
                    "gaf_names": d.get("gaf_names", []),
                    "convention": "M q'' + B q' + K q = q_dyn QHH(k) q + q_dyn QHG(k) w_g / V; k = w bref / V; e^{i w t}",
                    "matrices": idx}, "Index of matrices.op4")
                self.reg(p, "Index of matrices.op4 (name, size, reduced frequency)")
        if not d:
            for f in ("mat", "npz"):
                if f in self.fmts:
                    self.skip(f"matrices.{f}", "no matrix to write")
            return
        if "npz" in self.fmts:
            p = self.dir / "matrices.npz"
            np.savez_compressed(p, **{k: np.asarray(a) for k, a in d.items()})
            self.reg(p, f"Matrices (numpy): {len(d)} arrays")
        if "mat" in self.fmts:
            from scipy.io import savemat
            md = {}
            for k, a in d.items():
                if isinstance(a, (list, tuple)) and (not a or isinstance(a[0], str)):
                    c = np.empty((len(a), 1), dtype=object)                # cell array of strings
                    c[:, 0] = list(a)
                    md[k] = c
                else:
                    md[k] = a
            p = self.dir / "matrices.mat"
            savemat(p, md, do_compression=True, oned_as="column")
            self.reg(p, f"Matrices (MATLAB): {len(d)} variables")

    # ------------------------------------------------------------------ Nastran aero fragment
    def write_nastran_aero(self):
        case, mesh = self.case(), self.mesh()
        if mesh is None or not getattr(mesh, "surfaces", None):
            self.skip("nastran_aero", f"{self.what} has no lifting-surface panels")
            return
        p = self.dir / "nastran_aero.bdf"
        p.write_text(nastran_aero_text(mesh, case, self.v, self.last("gaf")), encoding="ascii", errors="replace")
        self.reg(p, "MSC Nastran SOL 145 aerodynamic bulk fragment (CAERO1, splines, AERO, MKAERO1, FLUTTER)")

    # ------------------------------------------------------------------ driver
    def run(self):
        t0 = time.perf_counter()
        self.prepare()
        self.log(f"formats {', '.join(self.fmts)} -> {self.dir}")
        if any(f in self.fmts for f in VISUAL):
            self.write_visual(self.datasets())
        if any(f in self.fmts for f in MATRIX):
            self.write_matrices()
        if "nastran_aero" in self.fmts:
            self.write_nastran_aero()
        dt = time.perf_counter() - t0
        self.log(f"{self.nfiles} files, {self.nbytes / 1e6:.2f} MB in {dt:.2f} s")
        self.out.summary["export"] = {"formats": list(self.fmts), "files": self.nfiles, "bytes": int(self.nbytes),
                                      "elapsed_s": round(dt, 2)}


def run_exports(out, values: dict):
    """Write the files of the ``export`` key of a finished route (``out`` = launcher ``Output`` whose
    ``kept`` dictionary the writers filled).  Unknown formats are logged and left out."""
    fmts = export_formats(values.get("export"))
    bad = [f for f in fmts if f not in FORMATS]
    if bad:
        out.log(f"  export: unknown format(s) {', '.join(bad)} ignored (valid: {', '.join(FORMATS)})")
    fmts = [f for f in fmts if f in FORMATS]
    if fmts:
        _Exporter(out, values, fmts).run()


# ======================================================================================================
# MSC Nastran aeroelastic bulk fragment
# ======================================================================================================
def _card(*fields) -> str:
    """Free-field bulk card (continuation lines start with a comma)."""
    f = []
    for x in fields:
        if x is None:
            f.append("")
        elif isinstance(x, (int, np.integer)):
            f.append(str(int(x)))
        elif isinstance(x, (float, np.floating)):
            s = f"{float(x):.8G}"
            f.append(s if any(ch in s for ch in ".E") else s + ".")
        else:
            f.append(str(x))
    lines = [",".join(f[:9])]
    for i in range(9, len(f), 8):
        lines.append("," + ",".join(f[i:i + 8]))
    return "\n".join(lines) + "\n"


def _w2gj_lines(mesh) -> list:
    """DMI W2GJ (one real column, one row per box in CAERO1 box-id order) of the jig shape: the slope
    [rad] at 3/4 of the box chord (the DLM control point, also for a zona7 panel mesh), LE up along the box
    normal, i.e. positive like a positive angle of attack on a box whose normal points up.  Empty for a flat
    jig or a mesh whose boxes are not the CAERO1 boxes of its surfaces."""
    from ..geometry import jig_slope_at
    js = getattr(mesh, "jig_slope", None)
    if js is None or not np.any(js) or sum(int(s.nspan) * int(s.nchord) for s in mesh.surfaces) != mesh.n:
        return []
    w = jig_slope_at(mesh, 0.75) if getattr(mesh, "panel_control", None) is not None else np.asarray(js, float)
    return ["$ jig shape (incidenceN / twistN / airfoilN): initial downwash angles W2GJ [rad] at the 3/4-chord\n"
            "$ points, one row per box in box-id order, sign of a positive angle of attack (LE up along the box\n"
            "$ normal).  Static aeroelasticity (SOL 144) reads W2GJ by name; check the sign convention of your\n"
            "$ Nastran version before use.\n",
            _card("DMI", "W2GJ", 0, 2, 1, 0, None, int(mesh.n), 1),
            _card("DMI", "W2GJ", 1, 1, *[float(q) for q in w])]


def nastran_aero_text(mesh, case, values: dict, gaf=None) -> str:
    """SOL 145 aerodynamic bulk data of the lifting surfaces: CAERO1 (+ AEFACT for non-uniform divisions),
    PAERO1, SPLINE1 (surface spline) or SPLINE2 (structural nodes on a line) + SET1, AERO, MKAERO1,
    FLUTTER / FLFACT and EIGR.  The structural model itself is not written."""
    from ..geometry import _spacing
    from ..launcher.builder import density, velocity_range
    v = values
    bref = float(getattr(case, "bref", None) or v.get("bref") or 1.0)
    mach = float(getattr(case, "mach", None) or v.get("mach") or 0.0)
    sym = {"symmetric": 1, "antisymmetric": -1}.get(str(getattr(mesh, "symmetry", "none")), 0)
    try:
        rho = density(v)
    except Exception:                                                     # noqa: BLE001
        rho = 1.225
    tab = gaf[1] if gaf else None
    ks = np.asarray(tab.k, float) if tab is not None else np.array([])
    modal = getattr(case, "modal", None)
    nodes = None if modal is None else np.asarray(modal.nodes, float)
    ids = None if modal is None else getattr(modal, "node_ids", None)
    nm = len(getattr(case, "names", []) or []) or int(v.get("nmodes", 10) or 10)
    L = ["$ ----------------------------------------------------------------------------------------------\n",
         "$ FLAAP export: MSC Nastran aeroelastic bulk fragment for SOL 145 (free-field cards, SI units)\n",
         "$ Written from the FLAAP lifting surfaces; it is NOT a complete deck.  You must add:\n",
         "$   - executive / case control: SOL 145, CEND, METHOD = 10, FMETHOD = 1, SPC / MPC, output requests\n",
         "$   - the structural model (GRID, elements, properties, materials, masses, SPC)\n",
         "$   - check that the SET1 grid ids below are the grids of that model"
         + (" (ids here are the FLAAP modal-model node ids)\n" if ids is not None else
            " (ids here are 1..N in FLAAP node order, the modal model carries no ids)\n"),
         "$   - control-surface cards (AESURF / AELIST) and structural damping (TABDMP1) if needed\n",
         "$ Conventions: x downstream, y right, z up; REFC = 2 * bref so that k = w REFC / (2 V) = w bref / V.\n",
         "$ Nastran numbers the boxes of a CAERO1 chordwise within a strip, strips from side 1-2 to side 4-3.\n",
         "$ ----------------------------------------------------------------------------------------------\n",
         _card("AERO", 0, None, 2.0 * bref, rho, sym, 0),
         _card("PAERO1", 1000)]
    line = None
    if nodes is not None and len(nodes) >= 2:
        c = nodes - nodes.mean(0)
        s = np.linalg.svd(c, compute_uv=False)
        if s[0] > 0 and s[1] < 1e-6 * s[0]:
            line = np.linalg.svd(c)[2][0]
            line = line if line[1] >= 0 else -line
    if nodes is not None:
        g = list(range(1, len(nodes) + 1)) if ids is None else [int(i) for i in ids]
        L.append(_card("SET1", 1, *g))
    if line is not None:
        a = nodes[int(np.argmin(nodes @ line))]
        z = np.array([0.0, 0.0, 1.0]) - line[2] * line
        z = z / np.linalg.norm(z) if np.linalg.norm(z) > 1e-6 else np.array([1.0, 0.0, 0.0])
        x = np.cross(line, z)
        L.append("$ structural nodes lie on a line: beam splines (SPLINE2) about the y axis of CORD2R 1;\n"
                 "$ DTHX = DTHY = 0: the grid rotations are attached (torsion comes from the rotation about the line)\n")
        L.append(_card("CORD2R", 1, 0, *[float(q) if abs(q) > 1e-12 else 0.0
                                         for q in np.concatenate([a, a + z, a + x])]))
    for i, s in enumerate(mesh.surfaces):
        eid = 100001 + 10000 * i
        nbox = int(s.nspan) * int(s.nchord)
        r, t = np.asarray(s.root_le, float), np.asarray(s.tip_le, float)
        lin_s, lin_c = s.span_spacing == "linear" if isinstance(s.span_spacing, str) else False, \
            s.chord_spacing == "linear" if isinstance(s.chord_spacing, str) else False
        ls = lc = None
        L.append(f"$ lifting surface {i + 1}: {s.name} ({s.nchord} x {s.nspan} boxes, ids {eid}..{eid + nbox - 1})\n")
        if not lin_s:
            ls = 201 + 2 * i
            L.append(_card("AEFACT", ls, *[float(q) for q in _spacing(int(s.nspan), s.span_spacing)]))
        if not lin_c:
            lc = 202 + 2 * i
            L.append(_card("AEFACT", lc, *[float(q) for q in _spacing(int(s.nchord), s.chord_spacing)]))
        L.append(_card("CAERO1", eid, 1000, None, None if ls else int(s.nspan), None if lc else int(s.nchord),
                       ls, lc, 1, *[float(q) for q in r], float(s.root_chord), *[float(q) for q in t],
                       float(s.tip_chord)))
        if nodes is None:
            L.append("$   no structural nodes in this run: add SPLINE1 / SET1 for this surface\n")
        elif line is not None:
            L.append(_card("SPLINE2", 301 + i, eid, eid, eid + nbox - 1, 1, 0.0, 1.0, 1, 0.0, 0.0))
        else:
            L.append(_card("SPLINE1", 301 + i, eid, eid, eid + nbox - 1, 1, 0.0))
    L.extend(_w2gj_lines(mesh))
    kk = [float(k) if k > 0 else 0.001 for k in ks] or [0.001, 0.05, 0.1, 0.2, 0.5, 1.0]
    if ks.size and np.any(ks <= 0):
        L.append("$ k = 0 of the FLAAP table replaced by 0.001 (MKAERO1 needs k > 0)\n")
    if not ks.size:
        L.append("$ no GAF table in this run: example reduced frequencies\n")
    for j in range(0, len(kk), 8):
        L.append(_card("MKAERO1", mach, None, None, None, None, None, None, None, *kk[j:j + 8]))
    L.append("$ flutter: PK method, density ratio / Mach / velocity lists; EIGR: normal modes of the structure\n")
    L.append(_card("FLUTTER", 1, "PK", 1, 2, 3, "L", nm))
    L.append(_card("FLFACT", 1, 1.0))
    L.append(_card("FLFACT", 2, mach))
    try:
        V = velocity_range(v) if "velocities" in v else np.array([float(v["velocity"])])
    except Exception:                                                     # noqa: BLE001
        V = np.array([])
    if V.size >= 3:
        L.append(_card("FLFACT", 3, float(V[0]), "THRU", float(V[-1]), int(V.size)))
    elif V.size:
        L.append(_card("FLFACT", 3, *[float(q) for q in V]))
    else:
        L.append("$ no speeds in the config: add FLFACT 3 (velocities)\n")
    L.append(_card("EIGR", 10, "MGIV", None, None, None, nm, None, None, "MASS"))
    L.append(_card("PARAM", "LMODES", nm))
    return "".join(L)
