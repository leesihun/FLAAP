"""Execute a resolved flat config and write the FLAAP output contract.

Output directory layout (read by FLAAP Studio, see ``docs/OUTPUT_FORMAT.md``).
Every result file is plain text in the config grammar (``key value`` lines and
``table ... end`` blocks, :mod:`flaap.io.results_txt`)::

    results.txt             title, model, mode, status, elapsed, summary, artifacts
    config_resolved.txt     the keys the route/mode reads incl. defaults, re-runnable (see resolved.py)
    log.txt                 run log
    modes.txt               modal table, nodes, connectivity, mode shapes, aero-box shapes
    aero_mesh.txt           aerodynamic boxes (corners, surfaces, control surfaces)
    cp.txt                  dCp per mode (and gust) at each reduced frequency
    flutter_<method>.txt    identified points and V-g / V-f per branch
    timehist_<name>.txt     time histories (gust, maneuver, freeplay, ASE)
    curves_<name>.txt       generic x-y curves (gust envelope, PSD, LCO amplitude, root locus)
    tsd_steady.txt          steady TSD Cp on the wing grid
    vlm_steady.txt          steady VLM polar and span loads (model uvlm)
    figures/*.png           matplotlib figures

``output_json true`` additionally writes the same content as ``*.json``.
"""
from __future__ import annotations

import json
import math
import os
import re
import time
import traceback
from pathlib import Path

import numpy as np

from ..atmosphere import MACH_TOL, mach_gap
from ..io.results_txt import write_result
from .builder import (GUST_PHASE_STEP, Case, build_case, case_k_values, density, tsd_alpha, tsd_beta, tsd_camber, tsd_lifting, tsd_thickness,
                      tsd_grid_options, tsd_steady_options, tsd_viscous_options, velocity_range, with_deck_sections)
from .parser import write_config
from .progress import run_log as _run_log


# ----------------------------------------------------------------- number helpers
def _num(x, sig=7):
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    x = float(x)
    return float(f"{x:.{sig}g}") if math.isfinite(x) else None


def jlist(a, sig=7):
    """numpy array -> nested list with NaN/inf -> null and limited digits."""
    a = np.asarray(a)
    if a.dtype.kind in "iub":
        return a.tolist()
    if a.ndim == 0:
        return _num(a, sig)
    return [jlist(r, sig) for r in a] if a.ndim > 1 else [_num(v, sig) for v in a.tolist()]


_REPO_ROOT = Path(__file__).resolve().parents[2]


def check_run_folder(directory, config_path=None):
    """Refuse an output folder that is not a run folder: the repository root (or a parent of it), or a folder that
    holds a ``configs/`` tree (the repository root or the config file's own ``configs`` parent).  ``Output`` opens
    ``log.txt`` / ``figures/`` there and ``_clear_previous_run`` deletes result files, so this runs before either.
    Raises ValueError; returns the resolved folder."""
    from . import words_spec as W
    folder = W.label("output_dir")
    d = Path(directory).resolve()
    roots = {_REPO_ROOT}
    if config_path is not None:
        for par in Path(config_path).resolve().parents:
            if par.name.lower() == "configs":
                roots.add(par.parent)
    for r in roots:
        if d == r or d in r.parents:
            raise ValueError(f"{folder} {str(d)!r} is the repository / project root or one of its parents, not a "
                             "run folder; give a folder of its own (default output/<config name>).")
    if (d / "configs").is_dir():
        raise ValueError(f"{folder} {str(d)!r} contains a configs/ tree, so it is a project folder, not a run "
                         "folder; give a folder of its own (default output/<config name>).")
    return d


class Output:
    def __init__(self, directory: Path, verbose=True, also_json=False):
        self.dir = check_run_folder(directory)
        self.also_json = also_json
        self._clear_previous_run()
        self.fig = self.dir / "figures"
        self.fig.mkdir(parents=True, exist_ok=True)
        self.artifacts: list[dict] = []
        self.summary: dict = {}
        self.warning_lines: list[str] = []         # log lines with WARNING (_log_warnings)
        self.load_records = []
        self.load_histories = {}
        self.verbose = verbose
        self._log = open(self.dir / "log.txt", "w", encoding="utf-8")
        self._init_progress()

    # ---- run progress (launcher/progress.py): stages, item counts, progress.txt ----
    LOG_EVERY = 10                 # loops longer than LOG_EVERY_ABOVE items: one log line per LOG_EVERY items
    LOG_EVERY_ABOVE = 30
    PROGRESS_MIN_DT = 0.25         # seconds between two item updates (stage changes and the last item always count)

    def _init_progress(self):
        self._p_t0 = time.monotonic()
        self._p_plan: list[str] = []
        self._p = {"state": "running", "stage": None, "stage_index": None, "stage_count": None,
                   "item_done": None, "item_total": None, "item_what": None}
        self._p_last = -1.0
        self._write_progress()

    def _write_progress(self):
        """Replace ``progress.txt`` atomically (temporary file, then rename); a failure only skips the update."""
        import os
        d = dict(self._p)
        d["elapsed_s"] = round(time.monotonic() - self._p_t0, 1)
        tmp = self.dir / "progress.tmp"
        try:
            from ..io.results_txt import result_text
            tmp.write_text(result_text("progress", d, "FLAAP run progress", "progress.txt"), encoding="utf-8")
            for _ in range(3):
                try:
                    os.replace(tmp, self.dir / "progress.txt")
                    break
                except PermissionError:          # a reader holds the file on Windows: try again
                    time.sleep(0.02)
        except OSError:
            pass
        self._p_last = time.monotonic()

    def plan(self, names):
        """Declare the stages of the route (plain words); ``stage(name)`` then finds its number in this list."""
        self._p_plan = [str(n) for n in names]

    def stage(self, name: str, index=None, count=None):
        """A new stage starts: log line ``[stage i/n] name`` and ``progress.txt``.  ``index`` / ``count`` default
        to the position of ``name`` in the plan and the plan length (none when the stage is not in the plan)."""
        if self._log.closed:
            return
        if index is None and name in self._p_plan:
            index, count = self._p_plan.index(name) + 1, len(self._p_plan)
        cur = self._p.get("stage_index")
        if name == self._p.get("stage") or (index is not None and cur is not None and index < cur):
            return                                   # the same stage again, or a later rebuild of an earlier one
        self._p.update(stage=str(name), stage_index=index, stage_count=count if index is not None else None,
                       item_done=None, item_total=None, item_what=None)
        self.log(f"[stage {index}/{count}] {name}" if index is not None else f"[stage] {name}")
        self._write_progress()

    def stage_after(self, name: str):
        """The stage that follows ``name`` in the plan (None at the end, before ``Writing results``, or unplanned)."""
        if name in self._p_plan:
            i = self._p_plan.index(name) + 1
            if i < len(self._p_plan) and self._p_plan[i] != "Writing results":
                return self._p_plan[i]
        return None

    def progress(self, done, total, what=""):
        """``done`` of ``total`` items (noun ``what``, e.g. "flight speeds") of the current stage are finished.
        At most a few updates per second reach the log and ``progress.txt``; the first and the last always do."""
        if self._log.closed:
            return
        done, total = int(done), int(total)
        what = str(what).replace(",", ";").replace("#", " ")
        self._p.update(item_done=done, item_total=total, item_what=what or None)
        quiet = done not in (0, total) and time.monotonic() - self._p_last < self.PROGRESS_MIN_DT
        long_loop = total > self.LOG_EVERY_ABOVE
        if done in (0, total) or (long_loop and done % self.LOG_EVERY == 0) or (not long_loop and not quiet):
            self.log(f"  {done} of {total} {what}".rstrip())          # a long loop: every tenth item reaches the log
        elif quiet:
            return
        self._write_progress()                                         # progress.txt follows the time throttle

    def finish(self, state: str, error: dict | None = None):
        """The run ended: ``state`` is ``finished`` or ``failed`` (written by ``run()`` on every path).
        ``error`` (``diagnostics.from_exception`` of an input-caused failure) adds ``error`` (the sentence),
        ``error_field`` (the key to change), ``error_hint`` and ``error_code`` to ``progress.txt``."""
        if not self._log.closed:
            self._p["state"] = state
            if error:
                self._p["error"] = error.get("message")
                for k, key in (("error_field", "field"), ("error_hint", "hint"), ("error_code", "code")):
                    if error.get(key):
                        self._p[k] = error[key]
            self._write_progress()

    # files of the output contract a previous run in the same folder may have left behind
    _STALE = ("results.txt", "results.json", "log.txt", "config_resolved.txt", "modes.txt", "cp.txt",
              "aero_mesh.txt", "trim.txt", "trim_sides.txt", "survey_cases.txt", "survey_loads.txt", "vn_diagram.txt",
              "matched_filter.txt", "element_stress.txt", "element_stress_right.txt",
              "element_stress_left.txt", "nodal_loads_sides.txt", "gust_envelope.csv", "gaf_table.txt", "gaf_table.npz",
              "flutter_*.txt", "flutter_*.json", "timehist_*.txt", "timehist_*.json", "curves_*.txt",
              "curves_*.json", "spanload_*.txt", "spanload_*.json", "tsd_steady*.txt", "tsd_steady*.json",
              "vlm_steady.txt", "vlm_steady.json", "uvlm_wake.txt", "uvlm_wake.json", "modes.json",
              "cp.json", "aero_mesh.json", "tsd_unsteady.npz", "derivatives.txt", "derivatives.json",
              "sensitivity_*.txt", "sensitivity_*.json", "uq_samples.txt", "ase_synthesis.txt", "study.txt",
              # net / nodal loads (loads_output, trim mode loads): loads_<run>.txt, loads_set_*.bdf|inp, nodal_loads.txt
              # and the default CLOAD / FORCE card names of the trim route (cload_file not given)
              "loads_*.txt", "loads_*.json", "loads_set_*.bdf", "loads_set_*.inp", "nodal_loads.txt",
              "static_displacement.csv", "elastica.csv", "elastica_convergence.csv", "elastica_pressure.csv",
              "case_manifest.json", "tsd_interaction.json", "vectors_loads_*.npz", "loads_hull.zip", "loads_hull_H*.zip", "loads_hull_maneuver*.zip", "tsd_periodic.npz", "structural_gust.csv", "structural_modes.csv", "structural_trim.csv", "structural_loads.csv",
              "nodal_loads.json", "cload.inp", "force.bdf")

    def _clear_previous_run(self):
        """Re-running into a folder that holds an earlier FLAAP result (results.txt present) removes that
        run's contract files first, so a gust run cannot show the flutter_*.txt of an earlier flutter run.
        Only FLAAP output names are touched (other files in the folder are kept)."""
        if not (self.dir / "results.txt").is_file():
            return
        import shutil
        for pat in self._STALE:
            for p in self.dir.glob(pat):
                if p.is_file():
                    p.unlink(missing_ok=True)
        for p in self.dir.glob("flutter_*"):
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
        fig = self.dir / "figures"
        if fig.is_dir():
            for p in fig.iterdir():
                if p.is_file() and p.suffix.lower() in (".png", ".gif"):
                    p.unlink(missing_ok=True)

    def log(self, *msg):
        s = " ".join(str(m) for m in msg)
        if "WARNING" in s:
            self.warning_lines.append(s)
        self._log.write(s + "\n")
        self._log.flush()
        if self.verbose:
            print(s, flush=True)

    def data(self, name: str, data: dict, kind: str, title: str):
        """Write the result file ``<name>.txt`` (contract dictionary ``data`` of ``kind``)."""
        stem = name[:-5] if name.endswith(".json") else name[:-4] if name.endswith(".txt") else name
        if kind == "loads" and data.get("peaks"):
            from ..load_cases import load_records
            self.load_records.extend(load_records(data, stem))
        write_result(self.dir / f"{stem}.txt", kind, data, title)
        self.artifacts.append({"file": f"{stem}.txt", "kind": kind, "title": title})
        _keep(self, "data", (stem, data, kind, title))
        if self.also_json:
            (self.dir / f"{stem}.json").write_text(json.dumps(data, separators=(",", ":"), allow_nan=False),
                                                    encoding="utf-8")

    def file(self, name: str, kind: str, title: str):
        self.artifacts.append({"file": name, "kind": kind, "title": title})

    def savefig(self, fig, name: str, title: str):
        import matplotlib.pyplot as plt
        try:
            fig.savefig(self.fig / name, dpi=110, bbox_inches="tight")
        except (ValueError, OverflowError, ArithmeticError, MemoryError, np.linalg.LinAlgError) as exc:
            self.log(f"  picture {name} not drawn ({exc}); the numbers are in the text files")   # never costs the run
            return
        finally:
            plt.close(fig)
        self.file(f"figures/{name}", "figure", title)

    def close(self):
        self._log.close()


def _keep(out, key: str, value):
    """Remember an object a writer already holds for the ``export`` key (:mod:`flaap.io.export`).
    ``out.kept`` exists only in a run that asked for exports, so this is a no-op otherwise."""
    kept = getattr(out, "kept", None)
    if kept is not None:
        kept.setdefault(key, []).append(value)


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


# ----------------------------------------------------------------- writers
def _modal_arrays(modal):
    """(nodes, shapes (Nn,6,nm), freq_hz, gen_mass, labels) for ModalModel or FlexibleAircraft."""
    if hasattr(modal, "freq_hz"):
        return modal.nodes, modal.shapes, np.asarray(modal.freq_hz), np.asarray(modal.gen_mass), \
            list(modal.labels or [f"mode {i + 1}" for i in range(modal.nmodes)])
    from scipy.linalg import eigh
    M, K = np.asarray(modal.M), np.asarray(modal.K)
    w2 = np.sort(np.real(eigh(K, M, eigvals_only=True)))
    return modal.nodes, modal.shapes, np.sqrt(np.maximum(w2, 0)) / (2 * np.pi), np.diag(M), list(modal.names)


def aero_corner_shapes(case: Case) -> np.ndarray:
    """(nm, N, 4) normal displacement of each aero mode at the box corners
    (linear chordwise extrapolation from the force and collocation points)."""
    m, md = case.mesh, case.modes
    xf, xc = m.force_point[:, 0], m.colloc[:, 0]
    dx = (xc - xf)[:, None]
    same = np.abs(dx) < 1e-9 * max(np.ptp(m.corners[:, :, 0]), 1e-12)   # zona7: both points at mid-box
    slope = np.where(same, md.hx_c, (md.h_c - md.h_f) / np.where(same, 1.0, dx))
    cx = m.corners[:, :, 0]                                    # (N,4)
    h = md.h_f[:, None, :] + (cx - xf[:, None])[:, :, None] * slope[:, None, :]
    h = np.transpose(h, (2, 0, 1))                              # (nm, N, 4)
    # boxes sharing a corner point extrapolate independently -> average them so
    # the deformed surface is continuous (no gaps between box strips)
    pts = m.corners.reshape(-1, 3)
    tol = 1e-6 * max(np.ptp(pts, axis=0).max(), 1e-12)
    _, inv = np.unique(np.round(pts / tol).astype(np.int64), axis=0, return_inverse=True)
    inv = inv.ravel()
    flat = h.reshape(h.shape[0], -1)
    acc = np.zeros((flat.shape[0], inv.max() + 1), dtype=flat.dtype)
    np.add.at(acc.T, inv, flat.T)
    cnt = np.bincount(inv)
    return (acc / cnt)[:, inv].reshape(h.shape)


def write_modes(out: Output, case: Case):
    _keep(out, "case", case)
    nodes, shapes, f, gm, labels = _modal_arrays(case.modal)
    nm = shapes.shape[2]
    u = np.transpose(shapes[:, :3, :], (2, 0, 1)).copy()         # (nm, Nn, 3)
    r = np.transpose(shapes[:, 3:6, :], (2, 0, 1)).copy()        # nodal rotations, same scaling as u
    us = np.ones(nm)
    for i in range(nm):
        s = np.abs(u[i]).max()
        if s > 0:
            u[i] /= s
            r[i] /= s
            us[i] = s
    # 10 / 12 digits: modes.txt is also FLAAP's neutral modal import format (structure modal_txt reads it back)
    data = {"name": getattr(case.modal, "name", "structure"), "labels": labels, "freq_hz": jlist(f, 12),
            "gen_mass": jlist(gm, 12), "nodes": jlist(nodes, 12), "shapes": jlist(u, 10),
            "structure": case.values.get("structure"),
            "shape_scale": jlist(us, 12)}         # shapes are normalised to max |u| = 1: physical = shapes * shape_scale
    if np.any(r != 0.0):
        data["rotations"] = jlist(r, 10)
    ids = getattr(case.modal, "node_ids", None)
    st_name = case.values.get("structure")
    if ids is not None and len(ids) == nodes.shape[0]:
        data["node_ids"] = [int(x) for x in np.asarray(ids).tolist()]
        data["node_id_source"] = f"id column of the nodes table = node ids of the source model (structure {st_name})"
    else:
        data["node_id_source"] = (f"none: structure {st_name} has no node ids of its own; the node column "
                                  "(1-based) is the only numbering")
    for key in ("quads", "tris", "edges"):
        if key in case.struct_vis:
            data[key] = case.struct_vis[key]
    if not any(len(case.struct_vis.get(k) or ()) for k in ("quads", "tris", "edges")):
        data["vis_edges"] = "none"                    # no element connectivity: viewers draw the nodes only
    if case.mesh is not None and case.modes is not None:
        h = aero_corner_shapes(case)[: len(labels)]
        hs = np.ones(h.shape[0])
        for i in range(h.shape[0]):
            s = np.abs(h[i]).max()
            if s > 0:
                h[i] /= s
                hs[i] = s
        data["aero_h"] = jlist(h, 5)
        data["aero_scale"] = jlist(hs, 6)
        data["aero_names"] = list(case.names)[: h.shape[0]]
    out.data("modes", data, "modes", "Mode shapes and frequencies")
    lines = ["mode  label                  freq [Hz]      omega [rad/s]   gen. mass"]
    for i, lab in enumerate(labels):
        lines.append(f"{i + 1:4d}  {lab:<20s} {f[i]:12.5f} {2 * np.pi * f[i]:14.5f} {gm[i]:12.5g}")
    out.summary["frequencies_hz"] = jlist(f, 6)
    out.summary.update(case.extra.get("structure_summary") or {})   # nastran bulk deck: skipped_cards, n_modes_*
    nrig = sum(1 for lab in labels if str(lab).lower().startswith("rigid"))
    # a deck's own rigid-body modes (rigid_body_axes / rigid_modes true) keep "mode N" labels: count them by frequency
    # (below 0.01 Hz, the threshold of nastran_fe's rigid-mode notice)
    nrig = max(nrig, int(np.sum(np.abs(np.asarray(f[: len(labels)], float)) < 0.01)))
    out.summary["n_modes_total"], out.summary["n_rigid_modes"] = len(labels), nrig
    if nrig or "n_modes_requested" in out.summary:
        out.summary["modes_note"] = (
            f"the analysis uses {len(labels)} modes ({len(labels) - nrig} elastic + {nrig} rigid-body), one flutter "
            "branch each; n_modes_requested / n_modes_returned count the elastic modes of the structure solver only")
    out.log("\n".join(lines))


def write_aero_mesh(out: Output, case: Case):
    _keep(out, "mesh", case)
    m = case.mesh
    data = {"corners": jlist(m.corners, 6), "surface_id": m.surface_id.tolist(),
            "surfaces": [s.name for s in m.surfaces], "symmetry": m.symmetry,
            "colloc": jlist(m.colloc, 6), "area": jlist(m.area, 6),
            "controls": {n: np.isfinite(x).tolist() for n, x in m.control.items()},
            "bref": case.bref, "mach": case.mach}
    out.data("aero_mesh", data, "aero_mesh", "Aerodynamic boxes")
    out.summary["n_boxes"] = int(m.n)
    write_geometry_report(out, m)


def write_geometry_report(out: Output, mesh):
    """Planform and jig shape of every lifting surface (flaap.geometry.surface_report): logged and written as
    ``summary.geometry.<surface>.*`` in results.txt.  Surfaces as modelled (one side of a symmetric half model)."""
    from ..geometry import Surface, surface_report
    surfs = [s for s in getattr(mesh, "surfaces", []) or [] if isinstance(s, Surface)]
    if not surfs:
        return
    rep = {}
    mirrored = mesh.symmetry in ("symmetric", "antisymmetric")
    lines = [f"lifting surfaces ({'one side; AR of the panel with its mirror image, ' if mirrored else ''}"
             f"symmetry {mesh.symmetry}):",
             "  surface         span [m]  area [m2]     AR  taper  LE/c4/TE sweep [deg]  dihedral  MAC [m] "
             "(x_le, y)        incid./twist root/tip [deg]"]
    for s in surfs:
        try:
            r = surface_report(s, mirrored=mirrored)
        except (TypeError, ValueError, ZeroDivisionError):
            continue
        rep[s.name] = {k: (_num(x) if isinstance(x, float) else x) for k, x in r.items() if k != "name"}
        lines.append(f"  {s.name:<14s} {r['span']:9.4g} {r['area']:10.4g} {r['aspect_ratio']:6.3g} {r['taper']:6.3g}"
                     f"  {r['sweep_le_deg']:6.2f}/{r['sweep_c4_deg']:6.2f}/{r['sweep_te_deg']:6.2f}"
                     f"  {r['dihedral_deg']:8.2f}  {r['mac']:7.4g} ({r['x_mac_le']:.4g}, {r['y_mac']:.4g})"
                     f"  {r['incidence_deg']:g} / {r['twist_root_deg']:.4g} / {r['twist_tip_deg']:.4g}"
                     + (f"  mean line {r['mean_line_root']} -> {r['mean_line_tip']}" if "mean_line_root" in r
                        else ""))
    if rep:
        out.summary["geometry"] = rep
        out.log("\n".join(lines))


def write_cp(out: Output, tab, title="Unsteady pressure dCp"):
    if tab.cp is None:
        return
    _keep(out, "cp", (tab, title))
    names = list(tab.names)
    cp = np.transpose(tab.cp, (0, 2, 1))                         # (nk, nm, N)
    if tab.cpg is not None:
        cp = np.concatenate([cp, tab.cpg[:, None, :]], axis=1)
        names.append("gust")
    d = {"k": jlist(tab.k), "modes": names, "re": jlist(cp.real, 5), "im": jlist(cp.imag, 5),
         "mach": tab.mach, "bref": tab.bref}
    if getattr(tab, "cp_note", None):                            # centreline boxes of a half model (aero.gaf)
        d["note"] = tab.cp_note
    out.data("cp", d, "cp", title)


def method_key(method: str) -> str:
    """'pk-method' -> 'pk', 'p-method (RFA state space)' -> 'p', 'k-method' -> 'k', 'g-method' -> 'g'."""
    m = str(method).strip().lower()
    for key in ("pk", "k", "p", "g"):
        if m == key or m.startswith(key + "-") or m.startswith(key + " "):
            return key
    return "".join(ch if ch.isalnum() else "_" for ch in m).strip("_") or "flutter"


def _flutter_point_modes(r, case, tab):
    """Aeroelastic eigenvector at every identified point (PK root nearest the point's frequency at its
    speed, from the same GAF table): what the structure actually does at flutter / divergence."""
    from ..flutter import flutter_mode
    if case is None or tab is None or getattr(case, "M", None) is None:
        return []
    names = list(case.names) if getattr(case, "names", None) else list(r.names)
    ex = getattr(case, "extra", None) or {}
    Cm, Khm = ex.get("flutter_C", None), ex.get("flutter_Kh", None)    # damping of the method (flutter_ext)
    res = []
    for i, p in enumerate(r.points[:12]):
        if not (np.isfinite(p.velocity) and p.velocity > 0):
            continue
        try:
            q, root = flutter_mode(case.M, case.K, tab, p.density, p.velocity, p.freq_hz,
                                   C=case.C() if Cm is None else Cm, Kh=Khm)
        except Exception:                                                # noqa: BLE001
            q = None
        if q is None:
            continue
        res.append({"point": i, "re": jlist(q.real, 6), "im": jlist(q.imag, 6), "names": names[:q.size],
                    "kind": p.kind, "velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz),
                    "root": [_num(root.real), _num(root.imag)], "_q": q})
    return res


def _flutter_mode_animation(out, case, r, key, title, modes):
    """figures/anim_flutter_mode_<key>.gif: the critical point's mode animated over one cycle,
    Re(q e^{i theta}) with q from :func:`_flutter_point_modes`."""
    from . import response as R
    c = r.critical()
    if c is None or not modes:
        return
    ic = r.points.index(c)
    m = next((m for m in modes if m["point"] == ic), None)
    if m is None:
        return
    q = m["_q"]
    th = np.linspace(0, 2 * np.pi, 37)[:-1]
    eta = np.real(q[None, :] * np.exp(1j * th)[:, None])
    names = m["names"]
    part = np.abs(q) ** 2 / np.sum(np.abs(q) ** 2)
    top = [j for j in np.argsort(-part)[:3] if part[j] > 0.02]
    sig = [(f"{names[j] if j < len(names) else j + 1} ({100 * part[j]:.0f}%, "
            f"{np.degrees(np.angle(q[j])):+.0f}°)", eta[:, j]) for j in top]
    what = "divergence" if c.kind == "divergence" else "flutter"
    try:
        R.write_animation(out, f"flutter_mode_{key}", case, th, eta,
                          f"{title}: {what} mode at V = {c.velocity:.4g} m/s, f = {c.freq_hz:.4g} Hz",
                          signal=sig, nframes=36, phase=True, color_label="w (mode, max q = 1)")
    except Exception as e:                                               # noqa: BLE001
        out.log(f"  animation flutter_mode_{key} failed: {e}")


def _flutter_crossings(out, r, key, data):
    """``crossings`` (every crossing sorted by speed, :func:`flaap.flutter.crossings`) and, when some roots run
    beyond the GAF table, the per-root flag ``k_extrapolated`` (k > kmax: extrapolated GAFs) with ``k_valid``."""
    from ..flutter import crossings
    rows = crossings(r)
    if rows:
        data["crossings"] = [{c: (_num(x) if isinstance(x, float) else x) for c, x in row.items()} for row in rows]
        out.summary[f"flutter_{key}_crossings"] = [
            {"velocity": _num(x["velocity"]), "freq_hz": _num(x["freq_hz"]), "kind": x["kind"], "type": x["type"],
             "mode": x["branch"] + 1, "name": x["name"]} for x in rows[:12]]
    kk = np.asarray(r.k, float)
    ext = np.isfinite(kk) & (kk > r.k_valid * 1.001)
    if np.isfinite(r.k_valid) and ext.any():
        data["k_valid"] = _num(r.k_valid)
        data["k_extrapolated"] = ext.astype(int).tolist()


FLIGHT_MACH_TOL = MACH_TOL     # same rule as the pre-run advice (flaap.atmosphere.mach_gap)


def flight_mach_check(values, V, rho, aero_mach):
    """Flight Mach number ``V / a`` at a flutter speed ``V`` [m/s] against the aerodynamic Mach number, where the
    speed of sound follows from the case: the altitude given (ISA + ``isa_delta_temp``), else the ISA altitude of
    the density.  Returns a dict ``flight_mach``, ``aero_mach``, ``speed_of_sound``, ``speed_of_sound_source``,
    ``mach_matched`` (compressibility factors within :data:`FLIGHT_MACH_TOL`, same flow regime) and
    ``mach_difference`` (relative difference of sqrt|1 - M^2|; left out next to Mach 1); None when the speed of sound is not known.  When the
    speed of sound comes from the density alone (no ``speed_of_sound``, no ``altitude``) the dict also carries
    ``flight_mach_note``: the flight Mach is a standard-atmosphere display value (the gas of a wind tunnel is not
    air at that altitude; give ``speed_of_sound`` or the fixed ``mach`` of the test)."""
    from ..atmosphere import altitude_from_density, isa, name as air_name
    values = values or {}
    note = None
    try:
        dT = float(values.get("isa_delta_temp", 0.0) or 0.0)
        if values.get("speed_of_sound") is not None:
            a, src = float(values["speed_of_sound"]), "specified sound speed"
        elif values.get("altitude") is not None:
            h = float(values["altitude"])
            a, src = isa(h, dT).speed_of_sound, f"{air_name()} at the altitude {h:g} m"
        elif rho is not None and 1e-4 <= float(rho) <= 1.9:
            h = altitude_from_density(float(rho))
            a, src = isa(h, dT).speed_of_sound, (f"{air_name()} at the altitude {h:.0f} m of the density "
                                                 f"{float(rho):.4g} kg/m^3")
            note = (f"the flight Mach number is from the {air_name()} at the density: the config gives neither "
                    "speed_of_sound nor altitude, so the speed of sound of the real gas is unknown (display only)")
        else:
            return None
    except (ValueError, TypeError):
        return None
    if not (np.isfinite(V) and V > 0 and a > 0) or aero_mach is None:
        return None
    mv, m = float(V) / a, float(aero_mach)
    matched, diff = mach_gap(mv, m)
    res = {"flight_mach": float(f"{mv:.5g}"), "aero_mach": float(f"{m:.5g}"),
           "speed_of_sound": float(f"{a:.5g}"), "speed_of_sound_source": src,
           "mach_matched": bool(matched)}
    if diff is not None:
        res["mach_difference"] = float(f"{diff:.4g}")
    if note:
        res["flight_mach_note"] = note
    return res


def _flight_mach_entry(out, case, c, r, tab, key):
    """Add the flight Mach number of the critical point ``c`` to ``summary.flutter_<key>`` and warn when the
    point is not matched (flight Mach differs from the aerodynamic Mach by more than the pre-run advice allows)."""
    from .. import notices
    from . import words_spec as W
    cs = case if case is not None else getattr(out, "case", None)
    vals = getattr(cs, "values", None)
    if vals is None or c is None or not np.isfinite(c.velocity):
        return
    am = getattr(tab, "mach", None)
    if am is None:
        am = vals.get("mach")
    rho = c.density if getattr(c, "density", None) not in (None, 0) and np.isfinite(getattr(c, "density", np.nan))         else getattr(r, "density", None)
    info = flight_mach_check(vals, c.velocity, rho, am)
    if info is None:
        return
    ent = out.summary.get(f"flutter_{key}")
    if not isinstance(ent, dict):
        return
    ent.update(info)
    if not info["mach_matched"]:
        size = (f" (the compressibility factor differs by {info['mach_difference']:.0%}, limit {FLIGHT_MACH_TOL:.0%})"
                if "mach_difference" in info else "")
        note = (f"flutter at {c.velocity:.4g} m/s is Mach {info['flight_mach']:g} in flight (speed of sound "
                f"{info['speed_of_sound']:g} m/s, {info['speed_of_sound_source']}), but the aerodynamics were "
                f"computed at {W.label('mach')} {info['aero_mach']:g}: not a matched point, the flutter speed is "
                f"not a flight result{size}; re-run with {W.label('mach')} {info['flight_mach']:.3g}")
        if vals.get("speed_of_sound") is not None:
            note = (f"Fixed aerodynamic Mach {am:g}, crossing V/a = {info['flight_mach']:g} "
                    f"using specified sound speed {info['speed_of_sound']:g} m/s. This is an unmatched sweep.")
        ent["mach_note"] = note
        # the pre-run advice (CFG-FLIGHT-003) is a warning only for a compressible aerodynamic Mach > 0 and not for
        # a heavy-gas speed of sound taken from the density alone; otherwise a notice
        heavy = vals.get("altitude") is None and info["flight_mach"] < info["aero_mach"]
        who = {"freq_open": "Open loop", "freq_closed": "Closed loop", "whirl_rotor": "Rotor aerodynamics only",
               "whirl_wing": "Wing aerodynamics only",
               "whirl_coupled": "Wing and rotor aerodynamics"}.get(key, f"{key.upper()} method")
        notices.warn(f"{who}: " + note, notice=not (info["aero_mach"] > 0 and not heavy))


def _unstable_entry(out: Output, r, key: str):
    """``summary.flutter_<key>_unstable_entry``: a branch already unstable where it enters the GAF table (k = kmax),
    whose onset lies on extrapolated GAFs below the reported answer (``flaap.flutter.unstable_entries``).  Only
    written when there is one; the crossings and the critical point are not changed."""
    from ..flutter import unstable_entries, unstable_entry_note
    ue = unstable_entries(r)
    if not ue:
        return
    e = ue[0]                                    # the lowest entry speed
    c = r.critical()
    ent = {"mode": int(e["branch"]) + 1, "name": e["name"], "entry_velocity": _num(e["entry_velocity"]),
           "entry_k": _num(e["entry_k"]), "entry_freq_hz": _num(e["entry_freq_hz"]), "entry_g": _num(e["entry_g"]),
           # None for the K method (it does not solve beyond the table)
           "onset_velocity_extrapolated": None if e["onset_velocity_extrapolated"] is None
           else _num(e["onset_velocity_extrapolated"]),
           "onset_k_extrapolated": None if e["onset_k_extrapolated"] is None else _num(e["onset_k_extrapolated"]),
           "kmax": _num(e["kmax"]),
           "critical_velocity": None if c is None else _num(c.velocity)}
    if e.get("entry_converged") is False:        # the PK root where it enters the table did not converge (entry_* None)
        ent.update(entry_converged=False, last_velocity=_num(e["last_velocity"]), last_k=_num(e["last_k"]),
                   last_g=_num(e["last_g"]))
    if len(ue) > 1:
        ent["modes"] = [int(x["branch"]) + 1 for x in ue]
    ent["note"] = unstable_entry_note(r, e)
    out.summary[f"flutter_{key}_unstable_entry"] = ent
    from .. import notices
    notices.warn(f"{key}: " + ent["note"])


def write_flutter(out: Output, r, case: Case, key: str | None = None, title: str | None = None, tab=None,
                  extra: dict | None = None):
    """``extra`` (flutter_ext): ``points`` (per-point columns), ``data`` (more file entries), ``modes_hook``
    (``f(point_modes, points)``), ``summary`` (more entries of the critical point)."""
    from ..flutter import tracking_warnings
    from . import response as R
    key = key or method_key(r.method)
    title = title or r.method
    wg = (getattr(case, "values", None) or {}).get("weak_crossing_g") if case is not None else None
    if wg is not None and float(wg) != r.weak_g:
        from ..flutter import identify
        identify(r, weak_g=float(wg))
    pts = [{"kind": p.kind, "branch": int(p.branch), "velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz),
            "k": _num(p.k), "density": _num(p.density), "g_slope": _num(p.g_slope),
            **({"source": p.source} if getattr(p, "source", "") else {})} for p in r.points]
    data = {"method": key, "method_title": title, "V": jlist(r.V), "freq": jlist(r.freq), "g": jlist(r.g),
            "k": jlist(r.k), "names": list(r.names), "density": r.density, "bref": r.bref,
            "g_struct": r.g_struct, "points": pts, "warnings": tracking_warnings(r),
            "weak_crossing_g": _num(r.weak_g) if r.weak_g is not None else None}
    from ..flutter import tracking_notice_details, tracking_notices
    nts = tracking_notices(r)
    if nts:
        data["notices"] = nts
        data["notice_details"] = tracking_notice_details(r)        # same order: the why and the rule, off the sentence
    _flutter_crossings(out, r, key, data)
    extra = extra or {}
    for d, e in zip(pts, extra.get("points") or []):
        d.update(e)
    data.update(extra.get("data") or {})
    modes = _flutter_point_modes(r, case, tab)
    if extra.get("modes_hook"):
        extra["modes_hook"](modes, pts)
    _keep(out, "flutter", (key, title, r, modes, case))
    if modes:
        data["point_modes"] = [{k: v for k, v in m.items() if k != "_q"} for m in modes]
    if r.converged is not None:
        data["converged"] = r.converged.tolist()
        data["iterations"] = r.iterations.tolist() if r.iterations is not None else None
        out.summary[f"flutter_{key}_converged"] = bool(np.all(r.converged))
    if getattr(r, "real_root", None) is not None:        # closed-loop p-k: real roots (f = 0 exactly), flagged per row
        data["real_root"] = np.asarray(r.real_root, int).tolist()
    out.data(f"flutter_{key}", data, "flutter", f"{title}: V-g / V-f")
    c = r.critical()
    out.summary[f"flutter_{key}"] = None if c is None else {
        "kind": c.kind, "velocity": _num(c.velocity), "freq_hz": _num(c.freq_hz), "mode": int(c.branch) + 1,
        "name": r.names[c.branch] if c.branch < len(r.names) else None,
        **({"source": c.source} if getattr(c, "source", "") else {})}
    if c is not None and extra.get("summary"):
        out.summary[f"flutter_{key}"].update(extra["summary"])
    if c is not None:
        _flight_mach_entry(out, case, c, r, tab, key)
        if r.converged is not None and not np.all(r.converged) and len(r.V) > 1 and np.all(np.diff(r.V[:, 0]) > 0):
            # roots lost only above the critical speed cannot hide a lower crossing: the reader compares the two speeds
            out.summary[f"flutter_{key}"]["unconverged_from"] = _num(float(r.V[~r.converged].min()))
    if c is not None and c.kind == "unstable-at-start":
        out.summary[f"flutter_{key}"]["note"] = "unstable at the lowest analysed speed; onset is below it"
    if c is not None and c.kind == "weak-crossing":
        out.summary[f"flutter_{key}"]["note"] = "weak instability candidate; small growth does not establish stability"
    _unstable_entry(out, r, key)
    weak = [p for p in r.points if p.kind == "weak-crossing"]
    if weak:
        out.summary[f"flutter_{key}_weak_crossings"] = [
            {"velocity": _num(p.velocity), "freq_hz": _num(p.freq_hz), "mode": int(p.branch) + 1} for p in weak[:12]]
    out.log(r.summary())
    _plt()
    ax = r.plot(title=title)
    out.savefig(ax[0].figure, f"flutter_{key}.png", f"{title}: V-g / V-f")
    d = out.dir / f"flutter_{key}"
    d.mkdir(exist_ok=True)
    r.write_legacy(str(d))
    if modes and case is not None and R.anim_enabled(case.values):
        _flutter_mode_animation(out, case, r, key, title, modes)


def write_timehist(out: Output, name: str, t, series: dict, title: str, meta=None, units=None):
    _keep(out, "timehist", (name, t, series, title))
    from .signal_units import COORDINATE_REASON, coordinate_units, fill_units   # the one table of signal units
    units, unknown = fill_units(series, units)
    case = getattr(out, "case", None)
    if unknown and case is not None:                   # modal coordinates: the unit follows from the model
        cu = coordinate_units(case)
        for k in list(unknown):
            if k in cu:
                units[k] = cu[k]
                unknown.remove(k)
    units.setdefault("t", "s")
    meta = dict(meta or {})
    if unknown:
        meta["units_unknown"] = unknown
        meta["units_unknown_reason"] = (COORDINATE_REASON if all(k.split(":")[0] in ("eta", "etad", "etadd")
                                                                for k in unknown) else
                                        "the name of the signal does not state its unit and the model gives none")
        out.log(f"  timehist_{name}: no unit known for {len(unknown)} column(s): {', '.join(unknown[:6])}"
                + (" ..." if len(unknown) > 6 else ""))
    out.data(f"timehist_{name}", {"t": jlist(t, 6), "series": {k: jlist(v, 6) for k, v in series.items()},
                                        "meta": meta, "units": units}, "timehist", title)
    plt = _plt()
    # physical series (gust, displacement, acceleration, station loads) before the modal coordinates
    keys = sorted((k for k in series if not k.endswith(":linear")),
                  key=lambda k: k.split(":")[0] in ("eta", "etad", "etadd"))[:6]
    fig, axs = plt.subplots(len(keys), 1, sharex=True, figsize=(7, 1.6 * len(keys) + 0.8), squeeze=False)
    for a, k in zip(axs[:, 0], keys):
        a.plot(t, series[k], lw=1.2)
        if k + ":linear" in series:                        # the linear model next to nonlinear elements
            a.plot(t, series[k + ":linear"], "--", color="0.5", lw=0.9, label="linear")
            a.legend(fontsize=7)
        a.set_ylabel(k, fontsize=8)
        a.grid(alpha=0.3)
    axs[-1, 0].set_xlabel("t [s]")
    fig.suptitle(title)
    out.savefig(fig, f"timehist_{name}.png", title)


def _tsd_pitch_curves(out, sol, result, k, amp):
    """First-harmonic Cp of the forced TSD pitch at up to four stations (``curves_tsd_pitch_yNN.txt``): the parts in
    phase with the pitch angle and 90 degrees ahead of it, as peak values of the given amplitude."""
    ns = sol.nspan
    for j in sorted({int(round(q)) for q in np.linspace(0, ns - 1, min(4, ns))}):
        up, lo = result.upper[1][j], result.lower[1][j]
        write_curves(out, f"tsd_pitch_y{j + 1:02d}", sol.wing_xi[j],
                     {"upper in phase": up.real, "upper 90 deg ahead": up.imag,
                      "lower in phase": lo.real, "lower 90 deg ahead": lo.imag},
                     f"Forced pitch {amp:g} deg, k = {k:g}: first-harmonic Cp at y = {sol.wing_y[j]:.3f}", "x/c", "first-harmonic Cp",
                     meta={"y": _num(sol.wing_y[j]), "eta": _num(sol.wing_eta[j]), "k": k, "amplitude_deg": amp})


def write_curves(out: Output, name: str, x, curves: dict, title: str, xlabel="", ylabel="", logy=False, meta=None,
                 no_plot=(), empty_reason: str | None = None) -> bool:
    """Write ``curves_<name>.txt`` and its figure.  A table in which no value of any column is finite is not written
    (an empty chart is not a result): ``curves_<name>_not_written`` in the summary gives the reason (``empty_reason``
    or a general sentence) and the function returns False."""
    finite = any(np.isfinite(np.asarray([np.nan if t is None else t for t in np.ravel(c)], float)).any()
                 for k, c in curves.items() if k not in no_plot)
    if not finite:
        out.summary[f"curves_{name}_not_written"] = empty_reason or (
            f"{title}: no finite value in any column, so the table and its figure are not written")
        out.log(f"  {title}: not written - {out.summary[f'curves_{name}_not_written']}")
        return False
    out.data(f"curves_{name}", {"x": jlist(x, 6), "curves": {k: jlist(v, 6) for k, v in curves.items()},
                                      "xlabel": xlabel, "ylabel": ylabel, "logy": logy, "meta": meta or {}},
             "curves", title)
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.5, 4))
    for k, v in curves.items():
        if k not in no_plot:                       # marker columns (e.g. diverged flags) are written, not plotted
            ax.plot(x, v, lw=1.3, label=k)
    if logy:
        ax.set_yscale("log")
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.grid(alpha=0.3)
    if len(curves) - len(no_plot) > 1:
        ax.legend(fontsize=8)
    ax.set_title(title)
    out.savefig(fig, f"curves_{name}.png", title)
    return True


def _set_equal_3d(ax, pts, zoom=1.0):
    lo, hi = pts.min(0), pts.max(0)
    ext = np.maximum(hi - lo, 0.05 * (hi - lo).max())
    ctr = 0.5 * (lo + hi)
    ax.set_xlim(ctr[0] - ext[0] / 2, ctr[0] + ext[0] / 2)
    ax.set_ylim(ctr[1] - ext[1] / 2, ctr[1] + ext[1] / 2)
    ax.set_zlim(ctr[2] - ext[2] / 2, ctr[2] + ext[2] / 2)
    try:
        ax.set_box_aspect(tuple(ext), zoom=zoom)
    except TypeError:                                   # matplotlib < 3.6
        ax.set_box_aspect(tuple(ext))


def plot_geometry(out: Output, case: Case):
    """Aircraft geometry: aero boxes (control surfaces coloured by control), structural / modal nodes
    (3-D view and plan view) -> figures/geometry.png."""
    if case.mesh is None:
        return
    plt = _plt()
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    m = case.mesh
    col = np.tile(np.array([0.80, 0.84, 0.90, 1.0]), (m.n, 1))
    handles = [Patch(facecolor=col[0], edgecolor="k", lw=0.3, label=f"aero boxes ({m.n})")]
    masks, j = {}, 0
    for name, xh in m.control.items():                   # hinge x per box (NaN off the control)
        g = np.asarray(m.control_gain.get(name, np.isfinite(xh).astype(float)))
        on = np.isfinite(xh) & (g != 0)
        if not on.any():
            continue
        same = next((n for n, mk in masks.items() if np.array_equal(mk, on)), None)
        sg = np.sign(g[on])
        pm = ", +/- gains" if (sg > 0).any() and (sg < 0).any() else ""
        if same:
            handles.append(Patch(facecolor="none", edgecolor="none", label=f"control {name} (same boxes as {same}{pm})"))
            continue
        masks[name] = on
        c = plt.cm.tab10(j % 10)
        j += 1
        col[on] = c
        handles.append(Patch(facecolor=c, edgecolor="k", lw=0.3, label=f"control {name} ({on.sum()} boxes{pm})"))
    nodes = np.asarray(getattr(case.modal, "nodes", None) if case.modal is not None else np.zeros((0, 3)),
                       float).reshape(-1, 3)
    sub = nodes[np.linspace(0, len(nodes) - 1, min(len(nodes), 2500)).astype(int)] if len(nodes) else nodes
    fig = plt.figure(figsize=(13, 5.6))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    ax.scatter(*sub.T, s=0.4, c="0.35", alpha=0.35, depthshade=False)
    ax.add_collection3d(Poly3DCollection(m.corners, facecolors=col, edgecolor="0.25", linewidths=0.05))
    _set_equal_3d(ax, np.vstack([m.corners.reshape(-1, 3), nodes]), zoom=1.35)
    ax.view_init(40, -125)              # >= 40 deg elevation: a ~35 deg V-tail / dihedral half is not edge-on
    ax.set_axis_off()
    ax.set_title("3-D view (structural nodes: grey)" if len(nodes) else "3-D view", fontsize=10)
    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(nodes[:, 1], nodes[:, 0], ".", color="0.45", ms=0.6, alpha=0.5, zorder=1)
    ax2.add_collection(PolyCollection(m.corners[:, :, [1, 0]], facecolors=col, edgecolors="0.3", linewidths=0.1,
                                      alpha=0.85, zorder=2))
    if len(nodes):
        handles.append(plt.Line2D([], [], ls="", marker=".", color="0.45", label=f"structural nodes ({len(nodes)})"))
    ax2.autoscale()
    ax2.set_aspect("equal")
    ax2.invert_yaxis()
    ax2.set_xlabel("y [m]")
    ax2.set_ylabel("x [m] (downstream)")
    ax2.set_title("plan view", fontsize=10)
    ax2.legend(handles=handles, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2,
               framealpha=0.9)                          # below the axes: never hides boxes
    fig.tight_layout()
    out.savefig(fig, "geometry.png", "Geometry: aero boxes, control surfaces" + (", structural nodes" if len(nodes) else ""))


def corner_displacements(case: Case, k: int = 4) -> np.ndarray | None:
    """(nm, N, 4, 3) display-only 3-D displacement of the aero box corners, from the structural modes:
    inverse-distance mean over the ``k`` nearest structural nodes of u + theta x r (rigid link to each node),
    so vertical surfaces (fins, winglets) follow the surface they are attached to and beam models keep twist.
    ``None`` when the modal model has no node shapes."""
    from scipy.spatial import cKDTree
    nodes, shapes, *_ = _modal_arrays(case.modal)
    if nodes is None or len(nodes) == 0 or shapes.shape[0] != len(nodes):
        return None
    pts = case.mesh.corners.reshape(-1, 3)
    kk = min(k, len(nodes))
    d, idx = cKDTree(nodes).query(pts, k=kk)
    d, idx = d.reshape(len(pts), kk), idx.reshape(len(pts), kk)
    w = 1.0 / np.maximum(d, 1e-9 * max(np.ptp(nodes, axis=0).max(), 1e-12)) ** 2
    w /= w.sum(1, keepdims=True)
    r = pts[:, None, :] - nodes[idx]                                # (P, k, 3)
    u = shapes[idx, :3, :]                                          # (P, k, 3, nm)
    th = shapes[idx, 3:6, :] if shapes.shape[1] >= 6 else np.zeros_like(u)
    u = u + np.cross(th, r[..., None], axisa=2, axisb=2, axisc=2)
    disp = np.einsum("pk,pkcm->mpc", w, u)                          # (nm, P, 3)
    return disp.reshape(disp.shape[0], *case.mesh.corners.shape)


def plot_modes(out: Output, case: Case):
    """3-D figure of the first modes on the aero surface (or structure nodes); rigid-body modes of a
    free-free model are skipped when elastic modes exist. Also writes the geometry figure.
    The aero boxes are drawn with the structural 3-D displacement (``corner_displacements``), coloured by
    the normal displacement the aerodynamics sees (``aero_corner_shapes``)."""
    plot_geometry(out, case)
    plt = _plt()
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    nodes, shapes, f, _, labels = _modal_arrays(case.modal)
    el = [i for i in range(len(labels)) if f[i] >= 0.1]
    allsel = (el if el and len(el) < len(labels) else list(range(len(labels))))[:48]
    h = aero_corner_shapes(case) if case.mesh is not None else None
    d3 = corner_displacements(case) if h is not None else None
    span = np.ptp(nodes, axis=0).max() if h is None else np.ptp(case.mesh.corners.reshape(-1, 3), axis=0).max()
    # six modes per figure: modes.png, modes_2.png, ... (every mode, up to 48)
    for page in range((len(allsel) + 5) // 6):
        sel = allsel[6 * page: 6 * page + 6]
        name = "modes.png" if page == 0 else f"modes_{page + 1}.png"
        _plot_mode_page(out, plt, Poly3DCollection, case, sel, nodes, shapes, f, labels, h, d3, span, name,
                        "Mode shapes" + (f" ({labels[sel[0]]} - {labels[sel[-1]]})" if page else ""))


def _plot_mode_page(out, plt, Poly3DCollection, case, sel, nodes, shapes, f, labels, h, d3, span, name, title):
    n = len(sel)
    ncol = 2 if n in (2, 4) else min(n, 3)
    nrow = (n + ncol - 1) // ncol
    fig = plt.figure(figsize=(4.6 * ncol, 3.6 * nrow))
    for p, i in enumerate(sel):
        ax = fig.add_subplot(nrow, ncol, p + 1, projection="3d")
        if h is not None:
            hi = h[i] / max(np.abs(h[i]).max(), 1e-30)
            c = case.mesh.corners.copy()
            if d3 is not None and np.abs(d3[i]).max() > 0:
                c += d3[i] / np.abs(d3[i]).max() * 0.15 * span
            else:
                c[:, :, 2] += 0.15 * span * hi * np.cos(case.mesh.gamma)[:, None]
                c[:, :, 1] -= 0.15 * span * hi * np.sin(case.mesh.gamma)[:, None]
            col = plt.cm.coolwarm(0.5 + 0.5 * hi.mean(axis=1))
            ax.add_collection3d(Poly3DCollection(c, facecolors=col, edgecolor="k", linewidths=0.15))
            pts = c.reshape(-1, 3)
        else:
            u = shapes[:, :3, i] / max(np.abs(shapes[:, :3, i]).max(), 1e-30) * 0.15 * span
            pts = nodes + u
            ax.scatter(*pts.T, s=4, c=u[:, 2], cmap="coolwarm")
        _set_equal_3d(ax, pts, zoom=1.1)              # true aspect: dihedral / V-tail angles not distorted
        ax.set_title(f"{labels[i]}  {f[i]:.3f} Hz", fontsize=9)
        ax.set_axis_off()
        ax.view_init(40, -125)
    fig.tight_layout()
    out.savefig(fig, name, title)


def plot_cp(out: Output, case: Case, tab, ik=None):
    if tab.cp is None:
        return
    plt = _plt()
    from matplotlib.collections import PolyCollection
    ik = (tab.k.size - 1) // 2 if ik is None else ik
    nm = min(tab.cp.shape[2], 4)
    fig, axs = plt.subplots(2, nm, figsize=(3.2 * nm, 5.8), squeeze=False)
    poly = case.mesh.corners[:, :, :2]
    for j in range(nm):
        for r, part in enumerate(("real", "imag")):
            v = getattr(tab.cp[ik, :, j], part)
            pc = PolyCollection(poly, array=v, cmap="RdBu_r", edgecolor="none")
            lim = np.abs(v).max() or 1.0
            pc.set_clim(-lim, lim)
            a = axs[r, j]
            a.add_collection(pc); a.autoscale(); a.set_aspect("equal")
            a.set_title(f"{tab.names[j]} {'Re' if r == 0 else 'Im'} dCp", fontsize=8)
            fig.colorbar(pc, ax=a, shrink=0.7)
    fig.suptitle(f"dCp at k = {tab.k[ik]:.3f}, M = {tab.mach}")
    fig.tight_layout()
    out.savefig(fig, "cp.png", f"dCp at k = {tab.k[ik]:.3f}")


def plot_gaf(out: Output, tab):
    plt = _plt()
    nm = min(tab.Q.shape[1], 4)
    fig, axs = plt.subplots(nm, nm, figsize=(2.4 * nm, 2.2 * nm), squeeze=False)
    for i in range(nm):
        for j in range(nm):
            a = axs[i, j]
            a.plot(tab.k, tab.Q[:, i, j].real, "b.-", lw=1, ms=3, label="Re")
            a.plot(tab.k, tab.Q[:, i, j].imag, "r.-", lw=1, ms=3, label="Im")
            a.set_title(f"Q[{i + 1},{j + 1}]", fontsize=8); a.tick_params(labelsize=6); a.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=6)
    fig.suptitle("Generalized aerodynamic forces vs k")
    fig.tight_layout()
    out.savefig(fig, "gaf.png", "GAF Q(k)")


# ----------------------------------------------------------------- GAF construction
def zona6_model(case: Case, log=None):
    """Wing + body model of the case (:func:`_wing_body_model`) with the air that flows through its bodies."""
    zm = _wing_body_model(case, log)
    flows = case.extra["zona6"].get("flows")
    if flows is not None and any(f is not None and f.inlet > 0.0 for f in flows):
        from ..aero.inlet_flow import InletFlow
        zm.inlet = InletFlow(zm.bodies, zm.bm, flows, zm.bref, zm.x_gust0)
    return zm


def _wing_body_model(case: Case, log=None):
    """Wing + body model of a case that has bodies: DLM + source panels below Mach 1 (aero_method zona6), the
    supersonic / sonic panels + axis doublets from Mach 1 up (zona7, sonic; :mod:`flaap.aero.supersonic_body`)."""
    from ..aero.zona6 import BodyModes, Zona6Model
    z = case.extra["zona6"]
    bm = z["body_modes"]
    ncol = case.modes.h_c.shape[1]
    if bm.d.shape[2] < ncol:                             # control columns: the body does not move
        pad = ((0, 0), (0, 0), (0, ncol - bm.d.shape[2]))
        bm = BodyModes(np.pad(bm.d, pad), np.pad(bm.dx, pad))
    if case.values.get("aero_method") in ("zona7", "sonic"):
        from .progress import run_log
        from ..aero.supersonic_body import SupersonicBodyModel
        slender = str(case.values.get("body_method", "zona6")).lower() == "slender"
        zm = SupersonicBodyModel(case.mesh if case.mesh.n else None, case.modes, z["bodies"], bm, case.mach,
                                 case.bref, interior=z["interior"], theory="slender" if slender else "linear",
                                 n_circ=int(case.values.get("body_n_circ", 12)), log=log or run_log)
        topt = _thickness_factors(case)[0]
        if topt and zm.nw:
            zm.set_thickness(topt["thickness_factor"], topt.get("thickness_rate_factor"))
        if str(case.values.get("body_thickness", "off")).lower() == "shock_expansion" and case.mach > 1.0:
            zm.body_thickness_info = zm.set_body_thickness()
        return zm
    if str(case.values.get("body_method", "zona6")).lower() == "slender":     # slender-body theory bodies
        from ..aero.slender_body import SlenderZona6Model
        return SlenderZona6Model(case.mesh if case.mesh.n else None, case.modes, z["bodies"], bm, case.mach,
                                 case.bref, interior=z["interior"],
                                 carry_load=bool(case.values.get("body_carry_load", True)))
    return Zona6Model(case.mesh if case.mesh.n else None, case.modes, z["bodies"], bm, case.mach, case.bref,
                      interior=z["interior"], wake=bool(z.get("wake")))


def _body_table(out: Output, case: Case, kv, keep_cp, label: str):
    """GAF table of the wing-body model of the case, with the body results the later steps read:
    ``(table, model)``."""
    t0 = time.perf_counter()
    zm = zona6_model(case, out.log)
    from .aero_db import attach_body_correction
    attach_body_correction(out, case, zm)
    with _k_items(zm, "solve", kv):
        tab = zm.table(kv, gust=True, keep_cp=keep_cp)
    case.extra["zona6_model"] = zm
    out.log(f"{label}, M = {case.mach} ({time.perf_counter() - t0:.1f} s)".replace("{nb}", str(zm.nb)))
    out.summary.update({"zona6_body_panels": int(zm.nb), "zona6_interior_boxes": int(zm.interior.sum())})
    from ..loads import zona6_body_info
    tab.zona6_bodies = zona6_body_info(zm, getattr(case.modal, "nodes", None))  # body loads at the stations (loads.py)
    if case.values.get("model") not in ("flutter", "aero", "modal"):      # routes with load outputs
        out.summary["station_loads_body"] = ("station loads and nodal load sets include the body panels beyond the cut "
                                             "(bodies attached to a grid or fitted to structural nodes) and leave out "
                                             "the carry-through boxes inside a body; span loads, and stations or "
                                             "monitor points that name surfaces or boxes, are lifting-surface boxes only")
        out.log("  bodies: station loads and nodal load sets include the body panels beyond the cut and leave out the "
                "carry-through boxes; span cuts, and stations that name surfaces, use wing boxes only")
    return tab, zm


def _thickness_factors(case: Case):
    """zona7 with section thickness: ``(options, info)`` with the factors F (``thickness_factor``) and H
    (``thickness_rate_factor``) per box, or ``({}, None)`` for flat boxes."""
    v, mesh = case.values, case.mesh
    ys = getattr(mesh, "thickness_slope", None)
    if ys is None:
        return {}, None
    from ..aero.section_thickness import zona7_rate_factor, zona7_thickness_factor
    sweep = str(v.get("thickness_sweep", "normal"))
    fz, info = zona7_thickness_factor(case.mach, ys, mesh.thickness_tan_sweep,
                                      float(np.radians(float(v.get("thickness_alpha", 0.0)))), sweep=sweep)
    topt = {"thickness_factor": fz}
    yl = getattr(mesh, "thickness_le_slope", None)
    if yl is not None:                  # Van Dyke theta-dot thickness terms (section_thickness.zona7_rate_factor)
        h = topt["thickness_rate_factor"] = zona7_rate_factor(case.mach, ys, yl, mesh.thickness_tan_sweep, sweep=sweep)
        info["H_min"], info["H_max"] = float(h.min()), float(h.max())
    return topt, info


def _thickness_options(out: Output, case: Case) -> dict:
    """Section thickness factors of the zona7 table, with their log lines and results."""
    topt, info = _thickness_factors(case)
    if info is None:
        return topt
    out.log(f"  zona7 + section thickness ({case.values.get('thickness_sweep', 'normal')} sweep): factor "
            f"{info['F_min']:.4g} .. {info['F_max']:.4g}"
            + (f", unsteady factor H {info['H_min']:.4g} .. {info['H_max']:.4g}" if "H_min" in info else "")
            + f", max |second-order term| {info['max_second_order']:.3g}, {info['n_subsonic_normal']} thick boxes with a "
            f"subsonic normal Mach number (min M_n {info['min_normal_mach']:.3g}) left linear")
    if info["max_second_order"] > 0.5:
        out.log("  WARNING the second-order thickness term exceeds 0.5 of the linear pressure: the slope "
                "series of the thickness correction is outside its range (Mach number near 1 or a "
                "thick section)")
    out.summary.update({"thickness_F_min": _num(info["F_min"]), "thickness_F_max": _num(info["F_max"]),
                        "thickness_max_second_order": _num(info["max_second_order"]),
                        "thickness_n_subsonic_normal": info["n_subsonic_normal"]})
    if "H_min" in info:
        out.summary.update({"thickness_H_min": _num(info["H_min"]), "thickness_H_max": _num(info["H_max"])})
    return topt


def _supersonic_body_table(out: Output, case: Case, kv, keep_cp, label: str):
    """zona7 / sonic with bodies (:class:`flaap.aero.supersonic_body.SupersonicBodyModel`)."""
    v = case.values
    if "zona7_fixed_cylinder" in v:
        raise ValueError("zona7_fixed_cylinder and bodies cannot be combined: use one of them")
    thick = bool(_thickness_options(out, case))
    tab, zm = _body_table(out, case, kv, keep_cp, label)
    slender = zm.theory == "slender"
    fat = _body_thickness_report(out, getattr(zm, "body_thickness_info", None))
    out.summary["body_method"] = "slender" if slender else "axis doublets"
    out.log("  bodies: " + ("slender-body theory forces" if slender else
                            "linear theory of the body axis (line doublets; exact for a slender cone at small angles)"
                            if case.mach > 1.0 else "compressible slender-body solution of Mach 1")
            + (f"; {sum(t.n for t in zm.tubes)} panels around the bodies carry the wing-body interference" if zm.tubes
               else "") + ("; bodies without an attached wing are coupled with the wing at their axis" if zm.free else "")
            + ("; the sections of the wing are thick" + ("" if fat else ", the bodies stay linear") if thick else "")
            + ("; the thickness of the bodies acts on their own lift" if fat else "" if thick else "; no thickness")
            + "; no separated flow")
    return tab


def _body_thickness_report(out: Output, info) -> bool:
    """Log lines and results of ``body_thickness shock_expansion``; True when a body has the thickness lift."""
    if not info:
        return False
    from ..notices import warn
    done = [d for d in info if "left" not in d]
    for d in done:
        out.log(f"  body {d['name']}: lift slope {d['linear']:.4g} (linear) -> {d['thick']:.4g} per rad on its largest section"
                + (f", centre of pressure x = {d['x_linear']:.4g} -> {d['x_thick']:.4g} m" if d["x_linear"] is not None else "")
                + (f"; {d['changed']}" if d["changed"] else ""))
    for d in info:
        if "left" in d:
            warn(f"Thickness of the bodies: {d['name']} keeps the linear lift, {d['left']}.")
    if done:
        out.summary["body_thickness"] = "shock_expansion"
        out.summary["body_lift_slope_bodies"] = [d["name"] for d in done]
        out.summary["body_lift_slope_linear"] = [_num(d["linear"]) for d in done]
        out.summary["body_lift_slope"] = [_num(d["thick"]) for d in done]
    return bool(done)


def _k_items(obj, name: str, kv):
    """Progress: one item per reduced frequency while the table loop calls ``obj.<name>`` once per k."""
    from . import progress as _progress
    return _progress.watch_method(obj, name, int(np.size(kv)) if np.size(kv) > 1 else 0, "reduced frequencies")


def gaf_table(out: Output, case: Case, keep_cp=True):
    out.stage("Aerodynamic matrices")
    tab = _gaf_table(out, case, keep_cp)
    gdir = getattr(case.mesh, "gust_dir", None)          # lateral part of gust_direction: antisymmetric gust
    if (getattr(case.mesh, "symmetry", "none") == "antisymmetric" and tab.Qg is not None
            and (gdir is None or abs(float(gdir[1])) < 1e-12)):
        # a vertical gust is a symmetric excitation: it does no work on antisymmetric modes.  The aero
        # methods build the same gust normalwash for every symmetry; the antisymmetric image would turn
        # it into a spurious force, so the gust column is exactly zero here.
        tab.Qg = np.zeros_like(tab.Qg)
        if tab.cpg is not None:
            tab.cpg = np.zeros_like(tab.cpg)
        zb = getattr(tab, "zona6_bodies", None)
        if zb is not None and zb.get("cpg") is not None:
            zb["cpg"] = np.zeros_like(zb["cpg"])
        if case.values.get("model") == "gust":
            out.log("  symmetry antisymmetric: the vertical gust excites no antisymmetric mode -> gust GAFs = 0 "
                    "(use symmetry symmetric or none for gust response)")
    _keep(out, "gaf", (case, tab))
    nxt = out.stage_after("Aerodynamic matrices")           # the stage that follows the GAF table in this route
    if nxt:
        out.stage(nxt)
    return tab


def _strip_table(out: Output, case: Case, kv):
    """aero_method strip: :func:`flaap.aero.strip.strip_mesh_table` on the box rows of the aero mesh (one strip per
    spanwise row), circulation function ``strip_theodorsen`` (exact | jones); the CAERO4 strips of an aero_deck take
    C(k), the lift slopes and the control surfaces of their PAERO4 (CIRC / LCIRC, CLA / LCLA, CAOC) instead.  A
    ``controlN`` or a PAERO4 control adds Theodorsen's flap terms on its strips."""
    from ..aero.strip import mesh_strips, strip_mesh_table
    from ..errors import InputError
    from ..notices import warn
    v, mesh = case.values, case.mesh
    if case.mach >= 1.0:
        raise InputError(f"aero_method strip is subsonic: mach {case.mach:g}", field_name="mach", hint="mach 0.5")
    kind = str(v.get("strip_theodorsen", "exact")).strip().lower()
    deck = case.extra.get("aero_deck")
    flaps = [b for g in (getattr(deck, "strips", None) or []) for l in g["flap"].values() for b in l]
    hinge = None
    if flaps:                                                 # PAERO4 CAOC: the front edge of the flap boxes
        hinge = np.full(mesh.n, np.nan)
        hinge[flaps] = 0.5 * (mesh.corners[flaps, 0, 0] + mesh.corners[flaps, 1, 0])
    try:
        parts = case.extra.get("spline_parts")                # flap / aileron of the FE model on its own hinge line
        if parts is not None:
            parts = None if str(v.get("spline_parts", "separate")) == "joined" else parts.boxes(mesh)
        st = mesh_strips(mesh, case.modes, hinge, join=not getattr(deck, "strips", None), parts=parts)
    except ValueError as exc:
        raise InputError(str(exc), field_name="aero_method", hint="aero_method dlm") from exc
    n = len(st["boxes"])
    st["factor"], st["weights"] = np.ones(n), np.ones((n, 3))
    x0 = _gust_origin(mesh)
    groups = [(np.arange(n), kind, None, "strip_theodorsen " + kind)]
    used = [kind]                                             # circulation function really used, per group
    if deck is not None and getattr(deck, "strips", None):
        first = np.array([int(b[0]) for b in st["boxes"]])
        groups, used = [], []
        for g in deck.strips:                                 # CAERO4 / PAERO4 of the deck
            sel = np.flatnonzero((first >= g["first"]) & (first < g["first"] + g["nbox"]))
            circ, text = g["circulation"], g["text"]
            if circ is None:                                  # PAERO4 CIRC > 0: the AEFACT group nearest in Mach
                m, circ = min(g["mach_table"], key=lambda r: abs(r[0] - case.mach))
                text += f" at M {m:g}" + ("" if abs(m - case.mach) < 1e-9 else f" (nearest to mach {case.mach:g})")
            fac = g["lift_slope_factor"]
            if isinstance(fac, tuple):                        # PAERO4 LCLA: lift slopes per strip
                m1, cl = min(fac[1], key=lambda r: abs(r[0] - case.mach))
                if fac[0] == "pg":
                    fac = cl * np.sqrt((1.0 - m1 ** 2) / (1.0 - case.mach ** 2))
                else:
                    fac = cl
                    text += f" at M {m1:g}" + ("" if abs(m1 - case.mach) < 1e-9 else f" (nearest to mach {case.mach:g})")
            st["factor"][sel], st["weights"][sel] = g["factor"], g["weights"]
            groups.append((sel, circ, fac, text))
            used.append(f"CAERO4 {g['eid']}: {g.get('circ_label', 'PAERO4')}" + (f" at M {m:g}" if g["circulation"] is None else ""))
        if "strip_theodorsen" in v and deck.strips:
            msg = (f"strip_theodorsen {kind} is not used on the CAERO4 strips of the aero_deck: their PAERO4 "
                   "(CIRC / LCIRC) gives the circulation function")
            out.log("  WARNING " + msg)
            warn(msg)
        rest = np.setdiff1d(np.arange(n), np.concatenate([g[0] for g in groups]) if groups else [])
        if rest.size:                                        # CAERO1 rows of a mixed deck: strip_theodorsen
            groups.append((rest, kind, None, f"CAERO1 box rows, strip_theodorsen {kind}"))
            used.append(f"CAERO1 box rows: {kind}")
    # box pressures for every route that asks for loads; flutter and divergence need the generalised forces only
    tab, loads = None, v.get("model") != "flutter" and (v.get("model"), v.get("mode")) != ("trim", "divergence")
    for sel, circ, fac, text in groups:
        sub = {k: ([x[i] for i in sel] if k == "boxes" else x if k in ("given", "camber", "apart", "mode_bend") else np.asarray(x)[sel])
               for k, x in st.items()}
        try:
            t = strip_mesh_table(mesh, case.modes, case.mach, case.bref, kv, circulation_kind=circ, pressures=loads,
                                 lift_slope_factor=fac, gust=True, x_gust0=x0, strips=sub,
                                 names=getattr(case.modes, "names", None) or case.names)
        except ValueError as exc:
            raise InputError(str(exc), field_name="nchord", hint="nchord 4") from exc
        if tab is None:
            tab = t
        else:
            tab.Q, tab.Qg = tab.Q + t.Q, tab.Qg + t.Qg
            if loads:
                tab.cp, tab.cpg = tab.cp + t.cp, tab.cpg + t.cpg
        out.log(f"  strips {len(sel)}: {text}")
    tsw = np.abs(np.asarray(mesh.tan_sweep, float))
    sweep = float(np.degrees(np.arctan(tsw.max()))) if tsw.size else 0.0
    n_flap = int(np.isfinite(st["x_hinge"]).sum())
    if n_flap:
        out.summary["strip_control_strips"] = n_flap
        out.log(f"  control surface or hinged part on {n_flap} strip(s): Theodorsen's flap terms (hinge at its leading "
                "edge, sealed gap)")
    for a, b in st["apart"]:
        a, b = (mesh.surfaces[i].name for i in (a, b))
        msg = (f"aero_method strip: surfaces {a} and {b} meet along the chord, but their span divisions differ: each is "
               f"taken as a wing of its own, without the effect of one on the other. Give {a} and {b} the same span "
               "divisions, then they are one section with a hinge between them")
        out.log("  WARNING " + msg)
        warn(msg)
    out.log(f"strip-theory GAF table: {kv.size} k values, {n} strips, M = {case.mach}"
            + ("" if case.mach == 0 else " (Prandtl-Glauert factor on the circulatory part unless PAERO4 CLA = 0)"))
    if loads:
        out.log("  the section lift, moment and hinge moment of each strip are spread over its boxes (flat-plate and "
                "elliptic loading) for the span, station and nodal loads")
    out.summary.update({"strip_count": n, "strip_theodorsen": used[0] if len(used) == 1 else "; ".join(used),
                        "strip_max_sweep_deg": _num(sweep)})
    if sweep > 10.0:
        msg = (f"aero_method strip: box rows swept up to {sweep:.1f} deg; strip theory takes streamwise sections "
               "without sweep terms (unswept wings only), use aero_method dlm for a swept wing")
        out.log("  WARNING " + msg)
        warn(msg)
    bend = float(np.max(st["bend"])) if n else 0.0
    if bend > 0.05:
        names = list(getattr(case.modes, "names", None) or case.names)
        bent = [str(names[i]) for i in np.flatnonzero(st["mode_bend"] > 0.05)]
        msg = (f"aero_method strip: {len(bent)} of {len(names)} modes bend the chord of some strips ("
               f"{', '.join(bent[:6])}{', ...' if len(bent) > 6 else ''}; up to {100 * bend:.0f} % of the strip motion); "
               "strip theory sees only the heave, pitch and flap rotation of each strip")
        out.log("  NOTE " + msg)
        warn(msg, notice=True)
    return tab


def _tsd_surface(case):
    """Check the built geometry too: imported structures may generate several surfaces."""
    from ..aero.tsd_planform import join_surfaces
    try:
        surf = join_surfaces(case.mesh.surfaces)        # adjoining panels: one half wing with cranked edges
    except ValueError as exc:
        raise ValueError(f"TSD needs one planar half wing: {exc}") from None
    if case.mesh.symmetry != "symmetric":
        raise ValueError("TSD requires symmetry symmetric (a half-wing with its root at y = 0)")
    return surf


def _tsd_modal_funcs(out, case):
    """``(funcs, names)`` of the TSD structural modes, after the checks of the modal model."""
    if not hasattr(case.modal, "freq_hz"):
        raise ValueError("aero_method tsd needs a clamped modal structure (not demo_aircraft)")
    if case.controls or len(case.names) != case.modal.shapes.shape[-1]:
        raise ValueError("TSD structural mode functions do not include control/hinge columns; "
                         "use an aerodynamic method that supports this coupling")
    if np.any(np.asarray(case.modal.freq_hz) <= 0):
        raise ValueError("TSD coupling requires clamped elastic modes, not rigid-body modes")
    # large FE models: the mode functions are splined on the planform node subset of the DLM spline
    # (the IPS solve is a dense O(n^3) pinv); models of <= 600 nodes use every node (mask None).
    # The mode functions are the case's own spline (beam / line-beam / plate, the DLM h and dh/dx), so a
    # stick model keeps its torsion (audit A3/U1; builder.tsd_mode_funcs)
    from .builder import spline_subset_mask, tsd_mode_funcs
    sub = spline_subset_mask(case.modal, case.extra)
    n_all = int(case.modal.nodes.shape[0])
    n_spl = n_all if sub is None else int(np.count_nonzero(sub))
    funcs, names = tsd_mode_funcs(case)
    if n_spl < n_all:
        out.log(f"  TSD spline: {n_spl} of {n_all} structural nodes (planform subset)")
    out.summary["tsd_spline_nodes"] = n_spl
    return funcs, names


def _tsd_static_mean(out, case, solver, funcs, v, eta0=None):
    """Mean flow on the wing deformed by its own lift at ``tsd_static_q`` (:mod:`flaap.aero.tsd_static`); returns the
    :class:`StaticShape` and leaves the flow in ``solver``."""
    from ..aero.tsd_static import StaticDivergence, deformed_mean_flow
    from ..errors import InputError
    q = float(v["tsd_static_q"])
    out.log(f"TSD static deformation at q = {q:g} Pa, {len(funcs)} modes")
    try:
        s = deformed_mean_flow(solver, funcs, case.K, q, bref=case.bref, eta0=eta0,
                               steady_options=tsd_steady_options(v))
    except StaticDivergence as exc:
        raise InputError(str(exc), field_name="tsd_static_q",
                         hint=f"tsd_static_q {0.8 * exc.q_divergence:.4g}   # below the divergence pressure") from None
    except RuntimeError:
        if solver.mean_flow is not None:             # keep the failed state in the results, as without deformation
            _write_tsd_mean(out, solver.mean_flow, case.mach, solver)
        raise
    if not s.converged:
        raise RuntimeError(f"The static shape of the wing at q = {q:g} Pa did not converge in {s.iterations} "
                           f"iterations (last change of the local incidence {np.degrees(s.history[-1]):.3g} deg). "
                           "Lower the dynamic pressure or the incidence.")
    div = "none" if not math.isfinite(s.q_divergence) else f"{s.q_divergence:.5g} Pa"
    out.log(f"TSD static shape: {s.iterations} iterations, tip deflection {s.deflection[-1]:.5g} m, tip twist "
            f"{s.twist_deg[-1]:+.4g} deg, CL {s.CL_undeformed:.4f} -> {s.CL:.4f}, static divergence about this flow {div}")
    big = float(np.abs(s.twist_deg).max(initial=0.0))
    if big > 5.0:
        out.log(f"  WARNING: the wing twists by {big:.3g} deg. The small-disturbance flow and the linear structure "
                "lose accuracy beyond a few degrees.")
    out.summary.update({"tsd_static_q": q, "tsd_static_iterations": s.iterations,
                        "tsd_static_tip_deflection": _num(s.deflection[-1]),
                        "tsd_static_tip_twist_deg": _num(s.twist_deg[-1]),
                        "tsd_static_CL_undeformed": _num(s.CL_undeformed)})
    if math.isfinite(s.q_divergence):
        out.summary["tsd_static_divergence_q"] = _num(s.q_divergence)
    else:
        out.summary.pop("tsd_static_divergence_q", None)
    return s


def _tsd_file_solver(out, v, base, surf, mach, say=False, frame=None, **more):
    """The TSD solver of ``surf`` about the steady flow of ``tsd_mean_file`` (:mod:`flaap.aero.tsd_background`)."""
    from ..aero.tsd_background import BackgroundError, Placement, apply, read_field
    from ..errors import InputError
    from ..aero.tsd_lifting import LiftingTSDSolver
    path, grid = (Path(base or ".") / str(v[k]) if v.get(k) else None for k in ("tsd_mean_file", "tsd_mean_grid"))
    place = Placement(v.get("tsd_mean_axes") or "x y z", float(v.get("tsd_mean_scale") or 1.0),
                      tuple(float(x) for x in v.get("tsd_mean_shift") or (0.0, 0.0, 0.0)))
    solver = LiftingTSDSolver(surf, mach, None, verbose=say, **tsd_grid_options(v), **more)
    try:
        fld = read_field(path, grid, place)
        info = apply(solver, fld, None if frame is None else frame.local)
    except BackgroundError as exc:
        raise InputError(str(exc), field_name="tsd_mean_file",
                         hint="tsd_mean_file flow.txt   # mach line, column names x y z cp, points around the wing") from None
    mean = solver.mean_flow
    out.log(f"TSD background flow of {surf.name}: {info['file']}, {info['points']} points, {info['quantity']}"
            + (", symmetric (no points below the wing)" if info["symmetric"] else "")
            + f"; CL {mean.CL:.4f}, supersonic points upper / lower {mean.n_supersonic} / {mean.n_supersonic_lower}")
    if info["surface_found"] < 0.5:
        out.log("  NOTE: the points do not show the thickness of the wing; the wing plane divides them.")
    if info["uncovered"] > 0:
        out.log(f"  WARNING: {100 * info['uncovered']:.0f} % of the wing has no point of the file within a tenth of the chord.")
    if fld.plot3d:
        out.log(f"  PLOT3D: {fld.plot3d['blocks']} block(s); left out {fld.plot3d['blanked']} blanked and "
                f"{fld.plot3d['repeated']} repeated points")
    out.summary.update(tsd_mean_file=info["file"], tsd_mean_quantity=info["quantity"], tsd_mean_points=info["points"],
                       tsd_mean_symmetric=info["symmetric"])
    return solver


def _tsd_static_curves(out, shapes, labels):
    """Deflection and twist along the span, one curve per static shape."""
    y = shapes[0].y
    write_curves(out, "tsd_static_deflection", y, {n: s.deflection for n, s in zip(labels, shapes)},
                 "Static deflection of the mid chord", "y [m]", "deflection [m]")
    write_curves(out, "tsd_static_twist", y, {n: s.twist_deg for n, s in zip(labels, shapes)},
                 "Static twist of the wing", "y [m]", "twist [deg], nose up positive")


def _tsd_static_q_note(out, v, rho, V):
    """The mean shape belongs to one pressure: say how far the critical speed is from it."""
    if v.get("tsd_static_q") is None or not V:
        return
    q, qf = float(v["tsd_static_q"]), 0.5 * rho * V * V
    out.summary["tsd_static_q_critical"] = _num(qf)
    out.log(f"The mean flow is that of the wing deformed at q = {q:.5g} Pa; the critical point lies at {qf:.5g} Pa"
            + (f". Set tsd_static_q to {qf:.4g} and run again for a consistent shape." if abs(qf / q - 1) > 0.02
               else ", so the shape and the critical point agree."))


def _increment_surface(out, case, name):
    """The region (:class:`flaap.aero.tsd_region.Region`) of the lifting surface that ``tsd_increment`` names;
    ``inner+outer`` joins the panels of a cranked wing."""
    from ..aero.tsd_region import frame, region
    from ..errors import InputError
    surfaces = case.mesh.surfaces
    names = [s.name for s in surfaces]
    # boxes inside a body only carry the lift across it: they have no flow of their own and are no part of the wing
    z = case.extra.get("zona6") or {}
    inside = np.asarray(z["interior"], bool) if z.get("interior") is not None else np.zeros(case.mesh.n, bool)
    hidden = {i for i in range(len(surfaces)) if inside[case.mesh.surface_id == i].all()}
    parts = [name] if name in names else [p.strip() for p in name.split("+")]
    for part in parts:
        if names.count(part) == 1:
            continue
        name = part
        raise InputError(f"tsd_increment names the surface {name!r}; the surfaces of this model are "
                         f"{', '.join(n for i, n in enumerate(names) if i not in hidden)}" + (" (a name used twice cannot be chosen)" if name in names else ""),
                         field_name="tsd_increment", hint=f"tsd_increment {names[0]}")
    index = tuple(names.index(p) for p in parts)
    try:
        reg = region(case.mesh, index)
    except ValueError as exc:
        raise InputError(f"tsd_increment {name}: {exc}", field_name="tsd_increment",
                         hint="join only the panels of one wing with +, separate wings with a comma") from None
    for i, other in enumerate(surfaces):
        if i in index or i in hidden:
            continue
        try:
            joined = frame([other, *(surfaces[j] for j in index)]).surface
        except ValueError:
            continue
        if joined.panels[0].name == other.name:
            raise InputError(f"tsd_increment {name}: the panel starts at the tip of '{other.name}', which belongs to "
                             "the same wing. The transonic flow needs the wing from its root on.",
                             field_name="tsd_increment", hint=f"tsd_increment {joined.name}")
        out.log(f"  WARNING: tsd_increment {name} ends where the panel '{other.name}' begins; its transonic flow then "
                f"has a wing tip there. Use {joined.name} for the whole wing.")
    if reg.frame.needs_coupling(case.mesh.symmetry) and not case.values.get("tsd_interaction"):
        raise InputError(f"tsd_increment {name}: the wing starts at y = 0 and the model is not a symmetric half model. "
                         "The transonic flow of one wing takes the other half as its mirror image; the difference needs "
                         "the coupled solution.", field_name="tsd_interaction", hint="tsd_interaction true")
    return reg


def _root_wall_note(out, solver, frame, v):
    """Say how the TSD flow is laid out for a tilted region and closed at the root of a wing that starts at a body side."""
    if not frame.identity:
        ang = math.degrees(math.atan2(frame.axis[2], abs(frame.axis[1])))
        side = "left side, " if frame.axis[1] < 0 else ""
        out.log(f"TSD region {solver.surface.name}: {side}{ang:.4g} deg to the horizontal, computed in its own "
                "plane with a flat wall at its root; y of its TSD results runs along the span. "
                + ("Its steady flow is the one of the file." if v.get("tsd_mean_file") else
                   f"Mean incidence normal to the surface: {frame.incidence(tsd_alpha(v), tsd_beta(v)):.4g} deg "
                   f"(angle of attack {tsd_alpha(v):g} deg, sideslip {tsd_beta(v):g} deg)."))
    elif solver.y0:
        out.log(f"TSD region {solver.surface.name}: the root lies at y = {solver.y0:g} m, the side of a body. The TSD "
                "flow takes a flat wall there; the shape of the body enters through the panel method only.")


def _coupled_increment(out, case, tab, keep_cp, model):
    from ..aero.tsd import TSDSolver
    from ..aero.tsd_lifting import LiftingTSDSolver
    from ..aero.tsd_coupling import regions, interact
    v = case.values
    base = case.extra.get("config_dir")
    grid = dict(tsd_grid_options(v), root_wall=True)
    patches, means = [], []
    for name,profile in regions(v["tsd_increment"]):
        reg = _increment_surface(out,case,name)
        i, surf, fr = reg.ids, reg.surface, reg.frame
        local = dict(v)
        if profile:
            local.pop("tsd_sections",None)
            local.update(tsd_thickness=profile,tsd_camber="flat")
        if v.get("tsd_mean_file"):
            lifting, solver = True, _tsd_file_solver(out,v,base,surf,case.mach,root_wall=True,frame=fr)
        else:
            local = with_deck_sections(local,case,surf)
            fld = _tsd_sections(out,local,base)
            th = None if fld is not None else tsd_thickness(local.get("tsd_thickness"))
            lifting = tsd_lifting(local,base) or surf.has_jig or tsd_beta(v) != 0.0
            kw = dict(alpha_deg=fr.incidence(tsd_alpha(local),tsd_beta(v)),camber=None if fld is not None else
                      tsd_camber(local.get("tsd_camber"))) if lifting else {}
            solver = (LiftingTSDSolver if lifting else TSDSolver)(
                surf,case.mach,th,sections=fld,verbose=False,viscous=tsd_viscous_options(v),**kw,**grid)
        ref = TSDSolver(surf,case.mach,None,verbose=False,**grid)
        out.log(f"TSD interaction: computing local mean for {name}")
        mean = solver.steady(**tsd_steady_options(local))
        ref.steady(**tsd_steady_options(local))
        if not patches:
            _write_tsd_mean(out,mean,case.mach,solver)
        else:
            data = _tsd_steady_data(mean,case.mach) if hasattr(mean,"cp_lower") else {
                "x":jlist(mean.x), "y":jlist(mean.y), "cp":jlist(mean.cp), "mach":case.mach,
                "cp_star":_num(mean.cp_star), "converged":bool(mean.converged),"residuals":jlist(mean.residuals)}
            out.data(f"tsd_steady_region{len(patches)+1}",data,"tsd_steady",f"Local TSD mean flow of {name}")
        if not mean.converged:
            out.summary["tsd_mean_converged"] = False
        solver.require_converged_mean_flow()
        ref.require_converged_mean_flow()
        _root_wall_note(out,solver,fr,v)
        means.append(dict(name=name,profile=solver.background["file"] if v.get("tsd_mean_file") else
                          profile or ("+".join(s.name for s in fld.sections) if fld is not None
                                      else str(local.get("tsd_thickness","flat"))),
                          iterations=int(mean.iterations),residual=float(mean.residuals[-1]) if mean.residuals else 0.,
                          lifting=bool(lifting)))
        patches.append((i,solver,ref))
    delta,diag = interact(case,tab,model,patches,v.get("tsd_interaction_rank"))
    _no_increment(delta["region_cp"] < 1e-9, v["tsd_increment"])
    entries = [s for row in diag for s in row["surfaces"]]
    scope = "Two-way linear perturbation coupling, separate local TSD mean flows, linear inter-surface and body kernels."
    out.summary.update(tsd_increment=v["tsd_increment"],tsd_scope=scope,tsd_regions=means,
                       tsd_interaction_delta=delta, tsd_interaction_residual=max(d["residual"] for d in diag),
                       tsd_interaction_truncation=max(s["truncation"] for s in entries),
                       tsd_max_linear_residual=max(s["linear_residual"] for s in entries),
                       tsd_transfer_error=max(s["transfer_error"] for s in entries),
                       tsd_pressure_correction=max(s["projection_change"] for s in entries))
    (out.dir/"tsd_interaction.json").write_text(json.dumps(
        dict(scope=scope,means=means,changes=delta,frequencies=diag),indent=2,allow_nan=False),encoding="utf8")
    out.file("tsd_interaction.json","data","TSD coupled residuals, projections and region data")
    out.log(scope)
    if not keep_cp:
        tab.cp = tab.cpg = None
    return tab


def _no_increment(zero, names):
    """A TSD correction whose mean flow is the flat plate of its own reference (CFG-TSD-020 for decks too)."""
    if zero:
        import warnings
        from ..notices import FlaapWarning
        warnings.warn(f"The TSD correction of {names} is zero: its mean flow is a flat plate at zero incidence, so the "
                      "aerodynamics stay linear. Give the wing section (tsd_thickness or tsd_sections).", FlaapWarning,
                      stacklevel=2)


def _increment(out, case, tab, keep_cp, model=None):
    from ..aero.tsd import TSDSolver
    from ..aero.tsd_lifting import LiftingTSDSolver
    from ..aero.tsd_transfer import add_increment
    v = case.values
    if not v.get("tsd_increment"):
        return tab
    if v.get("aero_method") not in ("dlm", "zona6") or not 0 <= case.mach < 1:
        raise ValueError("tsd_increment needs subsonic DLM or zona6")
    if v.get("tsd_interaction"):
        return _coupled_increment(out,case,tab,keep_cp,model)
    reg = _increment_surface(out, case, v["tsd_increment"])
    i, surf, fr = reg.ids, reg.surface, reg.frame
    base = case.extra.get("config_dir")
    grid = dict(tsd_grid_options(v), root_wall=True)
    if v.get("tsd_mean_file"):
        solver = _tsd_file_solver(out, v, base, surf, case.mach, root_wall=True, frame=fr)
    else:
        loc = with_deck_sections(v, case, surf)
        fld = _tsd_sections(out, loc, base)
        th = None if fld is not None else tsd_thickness(v.get("tsd_thickness"))
        lifting = tsd_lifting(loc, base) or surf.has_jig or tsd_beta(v) != 0.0
        kw = dict(alpha_deg=fr.incidence(tsd_alpha(v), tsd_beta(v)),
                  camber=None if fld is not None else tsd_camber(v.get("tsd_camber"))) if lifting else {}
        solver = (LiftingTSDSolver if lifting else TSDSolver)(surf, case.mach, th, sections=fld, verbose=False,
                                                              viscous=tsd_viscous_options(v), **kw, **grid)
    mean = solver.steady(**tsd_steady_options(v))
    solver.require_converged_mean_flow()
    _root_wall_note(out, solver, fr, v)
    _write_tsd_mean(out, mean, case.mach, solver)
    out.summary.update(add_increment(case, tab, i, solver, grid))
    _no_increment(out.summary["tsd_increment_norm"] == 0.0, v["tsd_increment"])
    out.summary["tsd_scope"] = "Local wing TSD increment only. Interference and body remain linear."
    out.log(out.summary["tsd_scope"])
    if not keep_cp:
        tab.cp = tab.cpg = None
    return tab


def _gaf_table(out: Output, case: Case, keep_cp=True):
    v = case.values
    from . import measured
    if measured.active(case):    # aero_derivativeN: the user's own stability derivatives in place of the computed ones
        return measured.measured_table(out, case, keep_cp, _gaf_table)
    if v.get("gaf_replace_file") and not case.extra.get("_gaf_replace_inner"):    # the user's own matrices / entries
        from .aero_db import replaced_table
        return replaced_table(out, case, keep_cp, _gaf_table)
    if not case.extra.get("_aero_db_inner"):
        from .aero_db import active, gaf_table_db
        if active(v):        # gaf_save / gaf_file / qhh_file / aero_cache / aic_correction (launcher.aero_db)
            return gaf_table_db(out, case, keep_cp, _gaf_table)
    kv = case_k_values(case)
    if v.get("aero_method", "dlm") == "tsd":
        from ..aero.tsd import TSDSolver, tsd_gaf_table
        surf = _tsd_surface(case)
        funcs, names = _tsd_modal_funcs(out, case)
        static = v.get("tsd_static_q") is not None              # mean flow on the wing bent by its own lift
        grid = tsd_grid_options(v)
        cfg_dir = case.extra.get("config_dir")
        cfd = bool(v.get("tsd_mean_file"))                      # steady flow from a flow-field file
        loc = v if cfd else with_deck_sections(v, case, surf)
        fld = None if cfd else _tsd_sections(out, loc, cfg_dir)   # tsd_sections / section files (None: names only)
        th = None if cfd or fld is not None else tsd_thickness(v.get("tsd_thickness"))
        has_jig = bool(getattr(surf, "has_jig", False))         # incidenceN / twistN / airfoilN: lifting mean flow
        lifting = tsd_lifting(loc, cfg_dir) or has_jig or static
        say = v.get("verbose", True) and _run_log               # the steps of the solver go into log.txt
        solver = None if lifting or cfd else TSDSolver(surf, case.mach, th, verbose=say, sections=fld,
                                                       viscous=tsd_viscous_options(v), **grid)
        msg = ""
        if cfd:
            solver = _tsd_file_solver(out, v, cfg_dir, surf, case.mach, say)
        elif lifting:
            from ..aero.tsd_lifting import LiftingTSDSolver
            a = tsd_alpha(v)
            solver = LiftingTSDSolver(surf, case.mach, th, alpha_deg=a,
                                      camber=None if fld is not None else tsd_camber(v.get("tsd_camber")),
                                      verbose=say, sections=fld, viscous=tsd_viscous_options(v), **grid)
            msg = (f", lifting mean flow alpha = {a:g} deg, camber {str(v.get('tsd_camber', 'flat')).lower() if fld is None else 'of the sections'}"
                   + (", jig shape (incidence / twist / mean line) of the surface" if has_jig else ""))
        shape = "steady flow of the file" if cfd else "thickness " + (
            str(v.get("tsd_thickness", "flat")).lower() if fld is None else "of the sections")
        out.log(f"TSD GAFs: M = {case.mach}, {shape}{msg}, {kv.size} k values")
        t0 = time.perf_counter()
        if static:
            _tsd_static_curves(out, [_tsd_static_mean(out, case, solver, funcs, v)], ["mean flow"])
            mf = solver.mean_flow
        else:
            mf = solver.steady(**tsd_steady_options(v))
        _write_tsd_mean(out, mf, case.mach, solver)
        solver.require_converged_mean_flow()
        with _k_items(solver, "generalized_forces", kv):
            tab = tsd_gaf_table(surf, case.mach, kv, case.bref, funcs, case.names, thickness=th, solver=solver,
                                gust=True, x_gust0=_gust_origin(case.mesh),
                                keep_cp=keep_cp, verbose=say,
                                resultants=bool(v.get("tsd_panel_loads")))
        if keep_cp:
            # TSD pressures live on a different grid. Keep that grid with the data;
            # never feed them to DLM-panel load integration by matching array lengths.
            np.savez_compressed(out.dir / "tsd_unsteady.npz", k=tab.k, x=solver.wing_x,
                                y=solver.wing_y, names=np.asarray(tab.names), cp=tab.cp, cpg=tab.cpg,
                                xi=solver.wing_xi, eta=solver.wing_eta, area=solver.wing_area,
                                cp_upper=tab.tsd_cp_upper[..., :-1],
                                cp_lower=tab.tsd_cp_upper[..., :-1]+tab.cp,
                                cpg_upper=tab.tsd_cp_upper[..., -1],
                                cpg_lower=tab.tsd_cp_upper[..., -1]+tab.cpg,
                                residuals=tab.tsd_linear_residuals, gamma=solver.gamma,
                                mach=case.mach, bref=case.bref)
            out.file("tsd_unsteady.npz", "data", "TSD unsteady pressures and gust on the TSD grid")
            if v.get("tsd_panel_loads"):
                from ..aero.tsd_transfer import project
                boxes, error, change = project(tab, case.mesh, case.modes, None)
                tab.cp, tab.cpg = boxes[..., :-1], boxes[..., -1]
                out.summary.update(tsd_transfer_error=error, tsd_pressure_correction=change)
                if change > 0.2:
                    out.log("  WARNING: pressure projection change exceeds 20%, check local load convergence")
            else:
                tab.cp = tab.cpg = None
        out.summary.update({"tsd_grid": list(solver.shape), "tsd_wing_grid": [solver.nchord, solver.nspan],
                            "tsd_gust_column": True,
                            "tsd_max_linear_residual": _num(np.max(tab.tsd_linear_residuals)),
                            "tsd_panel_loads_available": tab.cp is not None})
        if getattr(solver, "lifting", False):
            mf = solver.mean_flow
            out.log(f"TSD lifting mean flow: CL = {mf.CL:.4f}{'' if cfd else f', converged {mf.converged}'}; "
                    f"root shock x/c upper {mf.shock_upper[0]:.3f}, lower {mf.shock_lower[0]:.3f}")
            out.summary.update({"tsd_CL": _num(mf.CL), **({} if cfd else {
                "tsd_mean_converged": bool(mf.converged), "tsd_alpha_deg": mf.alpha_deg})})
        out.log(f"TSD GAF table done in {time.perf_counter() - t0:.1f} s")
        return tab
    method = v.get("aero_method", "dlm")
    if method in ("machbox", "piston"):
        from ..aero.supersonic import supersonic_gaf_table
        opts = {}
        if method == "machbox" and "machbox_nx" in v:
            opts["nx"] = int(v["machbox_nx"])
        if method == "piston":
            opts["sides"] = int(v.get("piston_sides", 2))
            out.summary["piston_sides"] = opts["sides"]
        if method == "piston" and int(v.get("piston_order", 2)) == 3:
            # third-order piston theory with the section thickness (flaap.aero.section_thickness)
            ys = getattr(case.mesh, "thickness_slope", None)
            opts.update(order=3, thickness_slope=None if ys is None else 2.0 * ys,
                        mean_alpha=float(np.radians(float(v.get("thickness_alpha", 0.0)))))
            tan = getattr(case.mesh, "piston_tan_sweep", None)       # CAERO5 / PAERO5 of aero_deck, per box
            y2 = getattr(case.mesh, "thickness_slope_sq", None)
            if y2 is not None:
                opts["thickness_slope_sq"] = y2
            if tan is not None:
                opts["tan_sweep"] = tan
            if getattr(case.mesh, "piston_alpha_table", None):
                from ..io.nastran_supersonic import piston_alpha
                opts["mean_alpha"] = piston_alpha(case.mesh, case.mach, out.log)
            pco = str(v.get("piston_coefficients", "piston"))
            if pco != "piston":         # Van Dyke coefficients, sweep correction (Nastran CAERO5 NTHRY 1 / 2)
                opts["coefficients"] = pco
                out.log(f"  piston order 3 with {pco} point-pressure coefficients")
            if ys is not None:
                from ..aero.section_thickness import box_tan_sweep, check_normal_mach, piston_thickness_factor
                if pco == "van_dyke_sweep":     # names the surfaces with M cos(sweep) <= 1 and their valid Mach
                    check_normal_mach(case.mesh, case.mach, tan)
                fp = piston_thickness_factor(case.mach, ys, opts["mean_alpha"], coefficients=pco, slope_sq=y2,
                                             tan_sweep=0.0 if pco == "piston" else
                                             box_tan_sweep(case.mesh) if tan is None else tan)
                out.log(f"  piston order 3 + section thickness: factor {fp.min():.4g} .. {fp.max():.4g}")
                out.summary.update({"thickness_F_min": _num(fp.min()), "thickness_F_max": _num(fp.max())})
        elif method == "piston":
            opts["van_dyke"] = int(v.get("piston_order", 2)) != 1
        t0 = time.perf_counter()
        tab = supersonic_gaf_table(case.mesh, case.modes, case.mach, case.bref, kv, method=method, gust=True,
                                   keep_cp=keep_cp, verbose=False, **opts)
        out.log(f"{'Mach box' if method == 'machbox' else 'piston theory'} GAF table: {kv.size} k values, "
                f"M = {case.mach} ({time.perf_counter() - t0:.1f} s)")
        return tab
    if method == "strip":                      # Theodorsen strip theory on the box rows (flaap.aero.strip)
        return _strip_table(out, case, kv)
    if method == "sonic":                      # panels at Mach 1 exactly (flaap.aero.sonic_panel)
        from ..aero.sonic_panel import sonic_gaf_table, sonic_requirements
        if not hasattr(case.mesh, "panel_control"):
            raise ValueError("aero_method sonic needs the box mesh of surfaceN or of a structure planform "
                             "(not the fixed demo_aircraft / legacy aero mesh)")
        if case.mach != 1.0:
            raise ValueError(f"aero_method sonic is for Mach 1 exactly; the table was asked at M = {case.mach:g}")
        notes = sonic_requirements(case.mesh, kmax=float(np.max(kv)), bref=case.bref)
        for level, code, msg in notes:
            out.log(f"  {level.upper()} {code}: {msg}")
        out.summary["sonic_mesh_warnings"] = [c for _lvl, c, _ in notes]
        if "zona6" in case.extra:
            return _supersonic_body_table(out, case, kv, keep_cp, f"Sonic wing-body GAF table: {kv.size} k values, "
                                          f"{case.mesh.n} boxes + {{nb}} body panels")
        t0 = time.perf_counter()
        tab = sonic_gaf_table(case.mesh, case.modes, case.bref, kv, gust=True, keep_cp=keep_cp)
        out.log(f"Sonic panel GAF table: {kv.size} k values, {case.mesh.n} boxes, M = 1 "
                f"({time.perf_counter() - t0:.1f} s)")
        return tab
    if method == "zona7":
        from ..aero.supersonic_panel import mesh_requirements, zona7_gaf_table
        if not hasattr(case.mesh, "panel_control"):
            raise ValueError("aero_method zona7 needs the box mesh of surfaceN or of a structure planform "
                             "(not the fixed demo_aircraft / legacy aero mesh)")
        pm = getattr(case.mesh, "panel_mach", None)
        if pm is not None and abs(pm - case.mach) > 1e-9:
            out.log(f"  WARNING zona7 control points were placed for M = {pm:g}, the table is at M = {case.mach:g}")
        notes = mesh_requirements(case.mesh, case.mach, kmax=float(np.max(kv)), bref=case.bref)
        for level, code, msg in notes:
            out.log(f"  {level.upper()} {code}: {msg}")
        out.summary.update({"zona7_control_min": _num(np.min(case.mesh.panel_control)),
                            "zona7_control_max": _num(np.max(case.mesh.panel_control)),
                            "zona7_mesh_warnings": [c for lvl, c, _ in notes if lvl != "notice"]})
        if "zona6" in case.extra:
            return _supersonic_body_table(out, case, kv, keep_cp, f"Supersonic wing-body GAF table: {kv.size} k "
                                          f"values, {case.mesh.n} boxes + {{nb}} body panels")
        topt = _thickness_options(out, case)
        t0 = time.perf_counter()
        if "zona7_fixed_cylinder" in v:
            from ..aero.fixed_cylinder import FixedCylinder
            if topt or v.get("model")!="flutter":
                raise ValueError("fixed cylinder supports linear thin-wing flutter only")
            coupled = FixedCylinder(case.mesh, case.modes, case.mach, case.bref, v["zona7_fixed_cylinder"])
            with _k_items(coupled,"solve",kv):
                tab = coupled.table(kv,keep_cp)
            checks = coupled.checks
            out.log(f"  zona7: {coupled.body.n} fixed cylindrical wall panels coupled to {case.mesh.n} wing boxes")
            out.log("  Linear perturbation only. No nose, caps, prescribed wall motion or gust column.")
            out.summary.setdefault("zona7_fixed_wall",{})[str(case.mach)] = dict(
                panels=coupled.body.n, min_rcond=min(d["rcond"] for d in checks),
                max_residual=max(d["residual"] for d in checks),
                max_wall_residual=max(d["wall_residual"] for d in checks))
            if keep_cp:
                np.savez_compressed(out.dir/"zona7_wall.npz",k=tab.k,mach=case.mach,
                        corners=coupled.body.corners,jump=coupled.jumps,names=np.asarray(tab.names),
                        rcond=[d["rcond"] for d in checks],wall_residual=[d["wall_residual"] for d in checks])
                out.file("zona7_wall.npz","data","Fixed wall sheet jumps, not absolute surface pressures")
        else:
            tab = zona7_gaf_table(case.mesh, case.modes, case.mach, case.bref, kv, gust=True, keep_cp=keep_cp,
                                  **topt)
        out.log(f"Supersonic panel (zona7) GAF table: {kv.size} k values, {case.mesh.n} boxes, "
                f"M = {case.mach} ({time.perf_counter() - t0:.1f} s)")
        return tab
    if method == "uvlm":
        from ..aero.uvlm import LinearUVLM
        if case.mach > 0.3:
            out.log(f"  note: the linearised UVLM is incompressible; mach {case.mach} is ignored")
        t0 = time.perf_counter()
        lin = LinearUVLM(case.mesh, case.modes, case.bref, float(v.get("wake_chords", 30.0)))
        tab = lin.gaf_table(kv, gust=True, keep_cp=keep_cp)
        case.extra["linear_uvlm"] = lin
        out.log(f"linearised UVLM GAF table: {kv.size} k values, {case.mesh.n} rings, {lin.nrow} wake rows "
                f"({time.perf_counter() - t0:.1f} s)")
        return tab
    if method == "zona6":
        tab, zm = _body_table(out, case, kv, keep_cp or bool(v.get("tsd_increment")),
                              f"ZONA6-type wing-body GAF table: {kv.size} k values, {case.mesh.n} DLM boxes + "
                              "{nb} body source panels")
        if hasattr(zm, "_strip_forces"):                 # body_method slender
            out.log("  body_method slender: the bodies carry slender-body-theory forces (axial line doublets, no "
                    "Mach correction); the DLM boxes and the bodies do not interact (see flaap/aero/slender_body.py)")
            out.summary["body_method"] = "slender"
        return _increment(out, case, tab, keep_cp, zm)
    from .aero_db import dlm_aero_model, finish_dlm
    am = dlm_aero_model(out, case)       # = AeroModel(mesh, modes, mach, bref) without aero_cache / aic_correction
    t0 = time.perf_counter()
    with _k_items(am, "solve", kv):
        tab = am.table(kv, gust=True, keep_cp=keep_cp or bool(v.get("tsd_increment")))
    out.log(f"DLM GAF table: {kv.size} k values, {case.mesh.n} boxes, M = {case.mach} "
            f"({time.perf_counter() - t0:.1f} s)")
    result = _increment(out, case, tab, keep_cp, am)
    finish_dlm(out, am)
    return result


def _stations(v):
    from ..loads import MonitorStation
    st = []
    for k in sorted(k for k in v if k.startswith("station") and k[7:].isdigit()):
        s = v[k]
        n = np.asarray([float(x) for x in s[4:7]])
        # a cut whose normal is mostly vertical (fin / V-tail root: the span axis is z) carries its load as the side
        # force Fy and the torsion Mz: they are written beside the usual Fz / Mx / My (the vertical shear Fz of a
        # vertical surface is ~0), see response.station_notes
        comps = ("Fy", "Fz", "Mx", "My", "Mz") if abs(n[2]) > 0.7 * np.linalg.norm(n) else ("Fz", "Mx", "My")
        st.append(MonitorStation(str(s[0]), [float(x) for x in s[1:4]], [float(x) for x in n],
                                 comps, surfaces=tuple(str(x) for x in s[7:]) or None))
    return st


def _monitors(out, v, case, base, stations=()) -> list:
    """Nastran MONPNT1 monitor points (AECOMP SET1 / CAERO / AELIST, AECOMPL) of the case's deck(s), as
    :class:`flaap.loads.MonitorPoint` (key ``monitor_points``: auto = when the deck holds MONPNT1, off = never).
    A monitor whose name equals a station name is renamed ``mon_<name>``."""
    if str(v.get("monitor_points", "auto")).strip().lower() in ("off", "none", "false", "no", "0"):
        return []
    from ..io.nastran_monitors import case_monitors
    try:
        mons = case_monitors(case, v, base, log=out.log)
    except Exception as exc:                                             # noqa: BLE001 - outputs only
        from ..notices import warn
        out.log(f"  monitor points skipped: {exc}")
        warn(f"monitor points skipped: {exc}")
        return []
    names = {s.name for s in stations}
    for m in mons:
        if m.name in names:
            out.log(f"  monitor point {m.name}: a station has the same name -> outputs mon_{m.name}.*")
            m.name = f"mon_{m.name}"
    return mons


def _attach_monitors(out, case, sysm, tab, mons):
    """Monitor-point output rows (aero / inertia / total) in the state-space system; ``None`` without monitors."""
    if not mons:
        return None
    if tab.cp is None:                     # stored aerodynamics without panel pressures (warned in aero_db)
        out.log("monitor points skipped: the stored aerodynamics hold no panel pressures")
        return None
    from ..loads import monitor_output_group
    nm = _monitor_mass(out, case)
    _, views = monitor_output_group(sysm, tab, case.mesh, case.modal, mons, nm is not None, nm=nm)
    return {"monitors": mons, "labels": {lab for s in views for lab in s.labels}, "inertia": nm is not None,
            "nm": nm}


def _monitor_mass(out, case):
    """Nodal mass model of the monitor inertia (:func:`flaap.loads_net.nodal_mass_model`), or None (logged)."""
    from ..loads_net import nodal_mass_model
    try:
        nm, why = nodal_mass_model(case)
    except Exception as exc:                                             # noqa: BLE001
        nm, why = None, str(exc)
    if nm is None:
        out.log(f"  monitor points: aerodynamic part only ({why or 'no nodal mass model'})")
    return nm


def _static_monitors(out, v, case, base, stations=()):
    """Monitor points of a static (trim) route: ``(views, inertia_rows, mon)`` - the output views to append to
    the station list of :class:`flaap.trim.StaticAeroelastic` (load rows by label), their inertia rows and the
    dict for :func:`_write_monitors` (``None`` without monitors)."""
    mons = _monitors(out, v, case, base, stations) if case.mesh is not None else []
    if not mons:
        return [], {}, None
    from ..loads import monitor_inertia_rows, monitor_views
    nm = _monitor_mass(out, case)
    views = monitor_views(mons, nm is not None)
    labs = [lab for s in views for lab in s.labels]
    inert = dict(zip(labs, monitor_inertia_rows(views, nm))) if nm is not None else {}
    return views, inert, {"monitors": mons, "labels": set(labs), "inertia": nm is not None, "nm": nm}


def _pop_monitors(loads: dict, mon) -> dict:
    """Monitor values taken out of a trim result's ``loads`` (they go to monitors_trim.txt)."""
    return {lab: loads.pop(lab) for lab in list(loads) if mon and lab in mon["labels"]}


def _write_monitors(out, run, mon, *, t=None, get=None, static=None, stats=None, note="", meta=None):
    """``monitors_<run>.txt`` (kind ``monitors``) and ``summary.monitor_points.<run>``."""
    if not mon:
        return
    from ..loads import monitor_file_data
    mons = mon["monitors"] if isinstance(mon, dict) else mon
    d = monitor_file_data(mons, t=t, get=get, static=static, stats=stats, kind_note=note, meta=meta)
    out.data(f"monitors_{run}", d, "monitors", f"Monitor points (Nastran MONPNT1): {run}")
    out.summary.setdefault("monitor_points", {})[run] = {"file": f"monitors_{run}.txt",
                                                         "monitors": [m.name for m in mons]}


def _station_method(case, want="both"):
    """FSM/MDM need the FE matrices; an imported modal model (f06) only gives the aerodynamic part."""
    return want if getattr(case.modal, "fe", None) is not None else "aero"


def _attach_stations(out, case, sysm, tab, st, want="both"):
    """Station-load outputs of the stations ``st`` on ``sysm``: ``want`` (``fsm`` or ``both``) with the FE matrices of
    the modal model.  Without them the nodal mass model of the deck (:func:`flaap.launcher.response.net_mass`) gives
    the net loads ``.fsm`` (and ``.mdm``), and the air load alone stands beside them (``.aero``); without any mass
    model the air load is all there is.  Returns ``(method, groups)``."""
    from ..loads import station_output_group
    from .response import net_mass
    method = _station_method(case, want)
    if method != "aero":
        return method, station_output_group(sysm, tab, case.mesh, case.modal, st, method)
    nm = net_mass(case)
    if nm is None:
        out.log("station loads: aerodynamic part only (no FE mass / stiffness matrices in this modal model)")
        return method, station_output_group(sysm, tab, case.mesh, case.modal, st, method)
    from ..loads_net import OTHER_MASS_HINT, other_surface_mass
    groups = station_output_group(sysm, tab, case.mesh, case.modal, st, want, nm=nm)
    if want == "fsm":                                       # say which one it is: .aero stands next to it
        groups[0].labels = [f"{l}.fsm" for l in groups[0].labels]
    groups += station_output_group(sysm, tab, case.mesh, case.modal, st, "aero")
    out.log("station loads: .fsm = net load (air load + inertia of the grids beyond the cut), .aero = air load alone")
    for s in st:
        t = other_surface_mass(case, nm, s)
        if t:
            out.log("  warning: " + t + OTHER_MASS_HINT)
    return want, groups


RFA_FIT_WARN = 0.05
NODAL_LOAD_TOL = 1e-3          # relative force / moment imbalance of the nodal loads that is reported


def _system(case: Case, tab, n_ctrl=0, out: Output | None = None, flutter_p: bool = False):
    """Roger RFA of ``tab`` and the state-space system.  ``flutter_p`` (flutter route, p method): the fit error per
    tabulated k is reported as well (``rfa_fit_error_k``, warning above RFA_K_WARN) and ``rfa_lag_opt true``
    optimises the lag roots (:func:`flaap.aero.rfa.optimise_lags`; default off = the default lags)."""
    from ..aero.rfa import fit_roger
    from ..timedomain import AeroelasticSystem
    nlag = int(case.values.get("nlag", 4))
    nlag_gust = str(case.values.get("nlag_gust", "auto")).strip().lower()
    ng = nlag_gust if nlag_gust == "auto" else int(nlag_gust)
    lag_opt = flutter_p and _truthy(case.values.get("rfa_lag_opt", False))
    if lag_opt:
        from ..aero.rfa import optimise_lags
        rfa = optimise_lags(tab, nlag, nlag_gust=ng)
    else:
        rfa = fit_roger(tab, nlag, nlag_gust=ng)
    err = float(getattr(rfa, "fit_error", np.nan))
    if out is not None:
        out.summary["rfa_fit_error"] = _num(err)
        out.log(f"Roger RFA: {nlag} lags, relative misfit |Q_rfa - Q| / |Q| = {err:.4f} over k = 0..{tab.k.max():g}")
        if lag_opt:
            e0 = float(getattr(rfa, "optimised_from", np.nan))
            out.summary["rfa_lags"] = jlist(np.asarray(rfa.beta, float), 5)
            out.summary["rfa_fit_error_default_lags"] = _num(e0)
            out.log(f"  optimised lag roots {', '.join(f'{b:.4g}' for b in np.asarray(rfa.beta, float))} "
                    f"(misfit {e0:.4f} with the default lags -> {err:.4f})")
        if flutter_p:
            _rfa_k_report(out, rfa, tab)
        _rfa_detail_report(out, case, rfa, err)
        _rfa_verdict(out, case, tab, rfa, err, nlag, flutter_p)
    names = case.names + case.controls[:n_ctrl]
    sysm = AeroelasticSystem(case.M, case.K, rfa, C=case.C(), n_ctrl=n_ctrl, names=names)
    _keep(out, "system", sysm)
    return sysm


RFA_ELEMENT_WARN = 0.25        # worst per-element RFA error that is flagged while the global error is small
RFA_K_WARN = 0.10              # p method: relative RFA error |Q_rfa(k) - Q(k)|_F / |Q(k)|_F flagged at any table k


def _truthy(x) -> bool:
    return x if isinstance(x, bool) else str(x).strip().lower() in ("1", "true", "yes", "on")


RFA_RIGID_TOL = 1e-4           # free-flying table: fit error below which the short period stops moving with the lags
RFA_SUGGEST_LAGS = (6, 8, 10, 12, 14, 16, 20)
RFA_SP_CHANGE_WARN = 0.10      # maneuver: relative change of the short-period frequency between two fits that is flagged
_RFA_USE = {"maneuver": "the maneuver response", "gust": "the gust response", "trim": "the trim result",
            "transient": "the transient response", "freeplay": "the limit-cycle result",
            "ase": "the control-loop result", "flutter": "the p-method roots", "tsd": "the p-method roots"}


def _free_flying(names) -> bool:
    return {"plunge", "pitch"} <= set(names)


def _artefact_check(case):
    """``f(rfa)`` -> growing root of the state-space model above the table (``AeroelasticSystem.fit_artefact``) at the
    speeds of the config, or None; ``None`` instead of a function when the config gives no single density or speed."""
    from ..timedomain import AeroelasticSystem
    v = case.values
    try:
        rho = float(density(v))
        Vs = [float(x) for x in np.atleast_1d(v["velocity"])] if v.get("velocity") is not None else []
        if v.get("velocities") is not None:
            lo, hi = [float(x) for x in v["velocities"]][:2]
            Vs += [lo, 0.5 * (lo + hi), hi]
    except (KeyError, TypeError, ValueError):
        return None
    Vs = [V for V in Vs if V > 0]
    if not Vs or not np.isfinite(rho):
        return None
    ns = np.atleast_2d(case.M).shape[0]
    return lambda rfa: AeroelasticSystem(case.M, case.K, rfa, C=case.C(), n_ctrl=rfa.A.shape[1] - ns).fit_artefact(Vs, rho)


def rfa_suggestion(tab, nlag: int, free: bool = False, artefact=None):
    """Smallest number of lag terms above ``nlag`` for which a refit of the stored table meets the limits
    (global error <= RFA_FIT_WARN and worst element <= RFA_ELEMENT_WARN; for a free-flying table, whose short period
    moves with the lag terms until the fit is converged, a global error <= RFA_RIGID_TOL), as
    ``{"nlag": n, "predicted_fit_error": e, "predicted_element_error": el}``; ``None`` when no count up to the
    largest tried meets them.  The refit is the one the run would do (same table, same weighting).  ``artefact``
    (:func:`_artefact_check`): counts whose model has a growing root above the table are left out; when no other
    count meets the limits, the one with the smallest error is returned with ``"meets_limit": False``."""
    from ..aero.rfa import fit_roger
    motion = tab.motion_only()
    lim = RFA_RIGID_TOL if free else RFA_FIT_WARN
    best = (np.inf, None)
    for n in RFA_SUGGEST_LAGS:
        if n <= nlag:
            continue
        try:
            r = fit_roger(motion, n)
            if artefact is not None and artefact(r):
                continue
        except (np.linalg.LinAlgError, ValueError):
            continue
        el = float(r.fit_error_element)
        res = {"nlag": int(n), "predicted_fit_error": _num(r.fit_error, 4), "predicted_element_error": _num(el, 3)}
        if r.fit_error <= lim and (not np.isfinite(el) or el <= RFA_ELEMENT_WARN):
            return res
        if r.fit_error < best[0]:
            best = (float(r.fit_error), dict(res, meets_limit=False))
    if artefact is not None and best[1]:
        now = fit_roger(motion, nlag)
        if best[0] < 0.8 * now.fit_error or artefact(now):
            return best[1]
    return None


def _rfa_artefact_report(out, case, tab, rfa, nlag, artefact):
    """``rfa_artefact_root`` and a warning when the model of this run has a growing root above the table."""
    from ..aero.rfa import fit_roger
    from . import words_spec as W
    root = artefact(rfa)
    if root is None:
        return
    out.summary["rfa_artefact_root"] = {k: _num(x, 4) for k, x in root.items()}
    motion = tab.motion_only()
    use = None
    for n in [m for m in (2, 3, 4, 6, 8, 10, 12, 14, 16) if m < nlag][::-1]:
        try:
            r = fit_roger(motion, n)
            if artefact(r) is None:
                use = (n, r)
                break
        except (np.linalg.LinAlgError, ValueError):
            continue
    msg = (f"The rational-function fit has a growing root at {root['freq_hz']:.4g} Hz (V = {root['V']:.4g} m/s), reduced "
           f"frequency {root['k']:.3g}, above the largest one of the table ({float(rfa.kmax):.3g}). It comes from the fit "
           "outside its data, not from the aircraft; a time response grows without limit because of it.")
    if use:
        out.summary["rfa_fit_suggestion"] = {
            "nlag": use[0], "predicted_fit_error": _num(use[1].fit_error, 4),
            "predicted_element_error": _num(use[1].fit_error_element, 3), "meets_limit": bool(use[1].fit_error <= RFA_FIT_WARN),
            "note": f"{W.label('nlag')} {nlag} -> {use[0]}: no growing root above the table"}
        msg += f" Use {W.label('nlag').lower()} {use[0]} (fit error {use[1].fit_error:.4g}, without such a root)"
    else:
        msg += f" Use fewer {W.label('nlag').lower()}"
    _rfa_warn(out, case, msg + f", or change {W.label('kmax').lower()}: a lower value fits better as long as the "
              "motion of interest stays below it.")


def _rfa_verdict(out, case, tab, rfa, err, nlag, flutter_p=False):
    """Result keys and the one ``warnings`` entry of a poor RFA fit, for every route that integrates the aerodynamics
    in time or runs the p method: ``rfa_fit_limit``, ``rfa_fit_ok`` (global error and worst element within their
    limits), ``rfa_fit_range_k`` (the reduced-frequency range the error is measured over) and, when it is poor,
    ``rfa_fit_suggestion`` (config keys and values to try, and the error the refit predicts)."""
    from . import words_spec as W
    el = float(getattr(rfa, "fit_error_element", np.nan))
    poor = bool(err > RFA_FIT_WARN)
    free = _free_flying(case.names)
    kpos = np.asarray(tab.k, float)[np.asarray(tab.k, float) > 0]
    out.summary["rfa_fit_limit"] = RFA_FIT_WARN
    out.summary["rfa_fit_ok"] = bool(not poor and not (np.isfinite(el) and el > RFA_ELEMENT_WARN))
    _note_gust_phase(out, case, tab)
    out.summary["rfa_fit_range_k"] = [_num(kpos.min(), 4), _num(kpos.max(), 4)] if kpos.size else None
    artefact = None if flutter_p else _artefact_check(case)     # the p method labels such roots itself (rfa-artefact)
    if artefact is not None:
        _rfa_artefact_report(out, case, tab, rfa, nlag, artefact)
    if not poor:
        return
    if "rfa_artefact_root" in out.summary:
        sug = None
    else:
        sug = rfa_suggestion(tab, nlag, free, artefact)
    use = _RFA_USE.get(str(case.values.get("model", "")), "the time-domain result")
    msg = (f"The rational-function fit of the aerodynamics is poor: relative error {err:.3f} over the reduced "
           f"frequencies {kpos.min():.3g} to {kpos.max():.3g} of the table (limit {RFA_FIT_WARN}). {use[0].upper()}{use[1:]} "
           "rests on that approximation, so treat it as not final.")
    if "rfa_artefact_root" in out.summary:
        sentence = " More lag terms do not help here: see the warning about the growing root."
    elif sug and sug.get("meets_limit") is False:
        sentence = (f" {W.label('nlag')} {sug['nlag']} lowers the error to {sug['predicted_fit_error']:.4g}; more of them "
                    "meet the limit only with a growing root above the table, which comes from the fit and not from the "
                    "aircraft. Compare the results of both counts.")
        out.summary["rfa_fit_suggestion"] = dict(
            sug, note=f"{W.label('nlag')} {nlag} -> {sug['nlag']}: predicted error {sug['predicted_fit_error']:.4g}, "
                      "still above the limit")
    elif sug:
        sentence = (f" Try {W.label('nlag').lower()} {sug['nlag']} (the refit predicts an error of "
                    f"{sug['predicted_fit_error']:.4g}" + (", the limit for a free-flying aircraft, whose short "
                    "period moves with the fit until it is converged" if free else "") + ").")
        out.summary["rfa_fit_suggestion"] = dict(
            sug, note=f"{W.label('nlag')} {nlag} -> {sug['nlag']}: predicted error {sug['predicted_fit_error']:.4g}")
    else:
        sentence = (f" More {W.label('nlag').lower()} (up to {RFA_SUGGEST_LAGS[-1]} did not reach the limit) or a "
                    f"lower {W.label('kmax').lower()} may help.")
    _rfa_warn(out, case, msg + sentence)


def _rfa_warn(out, case, msg):
    """Warning about the rational fit of a run.  A gust run solved on the tabulated GAFs (``gust_method`` /
    ``turbulence_method`` direct) does not use the fit: no warning.  ``turbulence_method auto`` decides later: the
    message waits in ``out.rfa_pending`` until the method is known."""
    from ..notices import warn
    v = case.values
    if v.get("model") == "gust":
        cont = v.get("mode") == "continuous"
        method = str(v.get("turbulence_method" if cont else "gust_method") or ("auto" if cont else "rfa")).lower()
        if method == "direct":
            out.log("  (the rational fit above is not used by the loads: method direct, tabulated GAFs)")
            return
        if cont and method == "auto":
            out.rfa_pending = getattr(out, "rfa_pending", []) + [msg]
            return
    if v.get("model") == "maneuver" and v.get("mode") != "checked" \
            and str(v.get("maneuver_method", "rfa")).lower() == "direct":
        out.log("  (the rational fit above is not used by the response: maneuver_method direct, tabulated GAFs)")
        return
    out.log(f"  warning: {msg}")
    warn(msg)


def _short_period_fit_check(out, case, tab, sysm, V, rho, wn, z, nlag):
    """Maneuver of a free-flying aircraft: where the short period lies in reduced frequency
    (``short_period_k``), the RFA error of the tabulated k around it (``rfa_fit_error_band``, k/3 .. 3k) and, when
    the global fit is poor, the short period of a converged refit (``short_period_wn_reference_fit``) with its relative
    change (``short_period_fit_change``; a warning above RFA_SP_CHANGE_WARN)."""
    from ..aero.rfa import fit_error_per_k, fit_roger
    from ..maneuver import short_period
    from ..notices import warn
    from ..timedomain import AeroelasticSystem
    from . import words_spec as W
    ksp = float(wn) * float(tab.bref) / float(V)
    out.summary["short_period_k"] = _num(ksp, 4)
    kk = np.asarray(tab.k, float)
    try:
        ek = fit_error_per_k(sysm.rfa, tab)
    except Exception:                                                   # noqa: BLE001
        return
    band = (kk >= ksp / 3.0) & (kk <= 3.0 * ksp) & (kk > 0)
    if band.any():
        out.summary["rfa_fit_error_band"] = {"k_from": _num(kk[band].min(), 4), "k_to": _num(kk[band].max(), 4),
                                            "error": _num(ek[band].max(), 4)}
    if out.summary.get("rfa_fit_ok", True):
        return
    motion = tab.motion_only()
    try:
        ref = fit_roger(motion, int((out.summary.get('rfa_fit_suggestion') or {}).get('nlag', RFA_SUGGEST_LAGS[-1])))
        ref_sys = AeroelasticSystem(case.M, case.K, ref, C=case.C(), n_ctrl=len(case.controls), names=sysm.names)
        wn_r, z_r, _ = short_period(ref_sys, V, rho)
    except Exception:                                                   # noqa: BLE001
        return
    ch = abs(wn - wn_r) / max(wn_r, 1e-30)
    out.summary["short_period_wn_reference_fit"] = _num(wn_r)
    out.summary["short_period_zeta_reference_fit"] = _num(z_r)
    out.summary["short_period_fit_change"] = _num(ch, 3)
    if ch > RFA_SP_CHANGE_WARN:
        warn(f"The short period moves with the rational-function fit: {wn:.3f} rad/s with {W.label('nlag').lower()} {nlag}, "
             f"{wn_r:.3f} rad/s with a converged refit ({100 * ch:.0f} % apart). It lies at reduced frequency "
             f"{ksp:.3g}, where the fit error is {float(ek[band].max()) if band.any() else float('nan'):.3g}; "
             "do not use the short-period frequency or damping as final.")


def _rfa_k_report(out, rfa, tab):
    """p method: RFA fit error at every tabulated k (``rfa_fit_error_k``, aligned with ``rfa_k``); a warning
    names the k where it exceeds RFA_K_WARN."""
    from ..aero.rfa import fit_error_per_k
    from ..notices import warn
    kk = np.asarray(tab.k, float)
    try:
        ek = fit_error_per_k(rfa, tab)
    except Exception:                                                   # noqa: BLE001
        return
    out.summary["rfa_k"] = jlist(kk, 5)
    out.summary["rfa_fit_error_k"] = jlist(ek, 4)
    i = int(np.argmax(ek))
    out.log(f"  per k: worst |Q_rfa - Q|_F / |Q|_F = {ek[i]:.4f} at k = {kk[i]:.4g}")
    bad = kk[ek > RFA_K_WARN]
    if bad.size:
        msg = (f"RFA fit error above {RFA_K_WARN} at {bad.size} of {kk.size} table k ({', '.join(f'{x:.3g}' for x in bad[:8])}"
               f"{' ...' if bad.size > 8 else ''}; worst {ek[i]:.3f} at k = {kk[i]:.3g}): p-method roots whose k lies "
               "there run on a poor GAF approximation.  Its crossings are checked against the PK equation with the "
               "tabulated GAFs (unconfirmed ones are labelled rfa-artefact).  Remedies: more lags (nlag), "
               "lag-root optimisation (rfa_lag_opt true), or a k list limited to / denser in the range the modes use")
        out.log(f"  warning: {msg}")
        warn(msg)


def _rfa_detail_report(out, case, rfa, err):
    """Worst-element Q fit error (all routes) and the gust-column fit (gust route: warning above RFA_FIT_WARN)."""
    names = list(getattr(rfa, "names", [])) or list(case.names)
    el = float(getattr(rfa, "fit_error_element", np.nan))
    if np.isfinite(el):
        i, j = (tuple(getattr(rfa, "fit_error_element_at", ())) + (0, 0))[:2]
        lab = f"Q[{names[i] if i < len(names) else i}, {names[j] if j < len(names) else j}]"
        out.summary["rfa_fit_error_element"] = _num(el)
        out.summary["rfa_fit_error_element_at"] = lab
        out.log(f"  worst element: {lab} relative misfit {el:.4f} (|fit - Q|_k / max(|Q|_k, 1% of the largest))")
        if el > RFA_ELEMENT_WARN and err <= RFA_FIT_WARN:
            msg = (f"RFA: element {lab} is fitted with a relative error {el:.3f} although the global error is "
                   f"{err:.4f}; check that coupling term against the PK method or change the number of lag terms (nlag)")
            _rfa_warn(out, case, msg)
    eg = float(getattr(rfa, "fit_error_gust", np.nan))
    if not np.isfinite(eg):
        return
    egm = getattr(rfa, "fit_error_gust_modes", None)
    ng = int(np.size(getattr(rfa, "gust_beta", rfa.beta)))
    worst = float(np.max(egm)) if egm is not None and np.size(egm) else np.nan
    wmode = names[int(np.argmax(egm))] if egm is not None and np.size(egm) and int(np.argmax(egm)) < len(names) else ""
    out.summary["rfa_nlag_gust"] = ng
    out.summary["rfa_fit_error_gust"] = _num(eg)
    out.summary["rfa_fit_error_gust_worst_mode"] = _num(worst)
    out.log(f"  gust column: {ng} lags, relative misfit {eg:.4f}; worst mode {wmode} {worst:.4f}")
    if case.values.get("model") == "gust" and eg > RFA_FIT_WARN:
        msg = (f"RFA gust column fit error {eg:.3f} > {RFA_FIT_WARN} with {ng} gust lags: the gust responses use "
               "a poor approximation of Q_g(k) (surfaces far behind the gust reference, e.g. a tail, need more lags); "
               "raise nlag_gust, or use a denser k list up to the highest gust reduced frequency")
        _rfa_warn(out, case, msg)


def _note_gust_phase(out, case, tab):
    """Warning when the k list is too coarse for the gust phase ``exp(-i k (x - x0) / b)`` at the rearmost boxes:
    the gust column then turns by more than GUST_PHASE_STEP between two tabulated k."""
    k = np.asarray(tab.k, float)
    if tab.Qg is None or case.values.get("model") != "gust" or k.size < 2 or not getattr(case.mesh, "n", 0):
        return
    x = case.mesh.colloc[:, 0]
    from ..notices import warn
    length = float(x.max() - x.min())
    step = float(np.max(np.diff(np.sort(k)))) * length / float(case.bref)
    out.summary["gust_phase_step_rad"] = _num(step)
    if step > GUST_PHASE_STEP * (1 + 1e-6):
        msg = (f"the gust phase over the aircraft length ({length:.3g} m) turns by {step:.2g} rad between two "
               f"tabulated k (> {GUST_PHASE_STEP:g}): the gust column is under-sampled at high k, high-frequency loads "
               f"(root shear, torsion) are unreliable; use steps of at most {GUST_PHASE_STEP * case.bref / length:.2g} in k_list")
        out.log(f"  warning: {msg}")
        warn(msg)


# ----------------------------------------------------------------- routes
def route_modal(out, v, base):
    if v.get("mode") in ("correlation", "update"):         # ground vibration test (flaap.gvt)
        from .gvt_routes import route_gvt
        return route_gvt(out, v, base)
    if v.get("mode") == "static":                          # deck loads -> displacements, element stresses
        from .static_routes import route_static
        return route_static(out, v, base)
    from .builder import modal_draws_aero
    if v.get("grid_force_balance"):
        from .builder import nastran_fe_deck
        if v.get("structure") != "nastran" or not nastran_fe_deck(v, base):
            from ..errors import InputError
            raise InputError("The grid point force balance needs the finite elements of a Nastran bulk or run deck.",
                             field_name="grid_force_balance",
                             hint="structure nastran with a .bdf / .dat file, or grid_force_balance false")
    case = build_case(v, base, need_aero=modal_draws_aero(v))
    write_modes(out, case)
    if case.mesh is not None:
        write_aero_mesh(out, case)
    if v.get("plots", True):
        out.stage("Figures")
        plot_modes(out, case)
    out.summary["nmodes"] = len(case.names)
    from ..io.structural_recovery import write_structural
    write_structural(out, case, "modes")
    if v.get("grid_force_balance"):
        from ..io.grid_forces import write_csv
        fe = case.extra["nastran_fe"]
        labels = list(fe.info["modes_full"])
        if not labels:
            raise ValueError("Modal grid forces require elastic modes")
        phi = np.column_stack([fe.info["modes_full"][k].ravel() for k in labels])
        omega = np.array([fe.info["omega_full"][k] for k in labels])
        terms = write_csv(out.dir/"grid_forces.csv",fe,phi,acceleration=-phi*omega**2)
        out.file("grid_forces.csv","data","Elastic modes, original deck units and basic axes")
        out.summary["grid_force_balance"] = dict(labels=labels,frequency_Hz=(omega/(2*np.pi)).tolist(),
            units="deck, unit generalized mass",max_free_residual=np.max(abs(terms["residual"]),axis=0).tolist(),
            relative_residual=[float(np.linalg.norm(r)/max(np.linalg.norm(e),1e-300))
                               for r,e in zip(terms["residual"].T,terms["elastic"].T)],file="grid_forces.csv")
    return case


def deflections(v: dict, controls) -> dict:
    """``deflections name, deg, name, deg, ...`` -> {control: deg}; unknown controls raise."""
    d = v.get("deflections")
    if d in (None, "none", "", []):
        return {}
    d = d if isinstance(d, list) else [d]
    if len(d) % 2:
        raise ValueError("deflections needs pairs: control name, deflection [deg], ...")
    out = {}
    for n, x in zip(d[0::2], d[1::2]):
        n = str(n)
        if n not in controls:
            from ..errors import InputError
            raise InputError(f"deflections: control {n!r} is not defined; controls: {', '.join(controls) or 'none'}",
                             field_name="deflections")
        out[n] = float(x)
    return out


def _camber_slope(mesh, camber):
    """Mean-line slope dz_c/dx at every box collocation point (3/4 of the box chord): the chordwise position
    xi along the strip from the summed box chords.  Body plates (auto fuselage) and fins (|dihedral| >= 60 deg)
    stay flat.  Used only for fixed box meshes (demo_aircraft / legacy) that cannot carry ``Surface`` jig data."""
    slope = np.zeros(mesh.n)
    for _, idx in mesh.strips():
        sf = mesh.surfaces[int(mesh.surface_id[idx[0]])]
        kind = str(getattr(sf, "kind", "") or "").lower()
        nm = str(sf.name).lower()
        if kind == "body" or "body" in nm or "fuselage" in nm:
            continue
        if abs(math.cos(float(mesh.gamma[idx[0]]))) < 0.5:
            continue
        ch = mesh.chord[idx]
        xi = (np.cumsum(ch) - 0.25 * ch) / ch.sum()
        slope[idx] = camber.slope(xi)
    return slope


def _wing_body_steady(out, v, mesh, mach: float, S: float, c_ref: float, x_ref: float, base=None):
    """model aero with bodyN: the steady VLM loads the lifting surfaces only, so the wing-body incidence
    derivatives are added from the zona6 panel method at k = 0 (DLM boxes + source-panel bodies), next to the
    DLM wing alone on the same boxes -> summary ``wing_body``."""
    import re
    keys = sorted((k for k in v if re.fullmatch(r"body\d+", k)), key=lambda s: int(s[4:]))
    if not keys:
        return None
    if mach >= 1.0 or mesh.symmetry == "antisymmetric" or not mesh.n:
        out.log("  bodyN: not used by the steady VLM" + (" (the VLM is subsonic)" if mach >= 1.0 else ""))
        return None
    from ..aero.gaf import AeroModel, rigid_aero_modes
    from ..aero.zona6 import inside_body, merge_bodies, wing_body_alpha
    half = mesh.symmetry == "symmetric"
    na, nc = int(v.get("body_n_axial", 16)), int(v.get("body_n_circ", 12))
    bl = []
    from .builder import bodies_with_wake, body_flows, body_panels   # bodyN shape or its body_sectionsN table
    for k in keys:
        p = v[k] if isinstance(v[k], list) else [v[k]]
        yn, L = float(p[2]), float(p[4])
        centre = abs(yn) <= 1e-9 * L
        bl.append(body_panels(v, k, na, max(3, nc // 2) if half and centre else nc, half and centre, len(bl),
                              base)[0])
    bp = merge_bodies(bl)
    if half:
        bp.symmetry = mesh.symmetry
    interior = inside_body(mesh.center, bp)
    bp, wake = bodies_with_wake(v, bp, mesh.center, interior, out.log)
    flows = body_flows(v, keys, bp, out.log)
    t0 = time.perf_counter()
    r = wing_body_alpha(mesh, bp, mach, x_ref, interior, wake=wake, flows=flows)
    _keep(out, "steady_bodies", (bp, r["cp_body"]))
    cpw = np.real(AeroModel(mesh, rigid_aero_modes(mesh, x_ref, ("alpha",)), mach, 1.0).table(
        [0.0], gust=False).cp[0][:, 0])
    Fw = cpw * mesh.area * mesh.normal[:, 2]
    CLw = float(Fw.sum() / S)
    Cmw = float(-(Fw * (mesh.force_point[:, 0] - x_ref)).sum() / (S * c_ref))
    CL = (r["L_wing"] + r["L_body"]) / S
    Cm = (r["M_wing"] + r["M_body"]) / (S * c_ref)
    wb = {"method": "zona6 panel method at k = 0 (DLM boxes + source-panel bodies)", "bodies": len(keys),
          "body_panels": int(bp.n), "carry_through_boxes": int(interior.sum()),
          "CL_alpha_per_rad": _num(CL), "Cm_alpha_per_rad": _num(Cm),
          "CL_alpha_body_per_rad": _num(r["L_body"] / S), "CL_alpha_exposed_wing_per_rad": _num(r["L_wing"] / S),
          "CL_alpha_wing_alone_dlm_per_rad": _num(CLw), "Cm_alpha_wing_alone_dlm_per_rad": _num(Cmw),
          "note": "on s_ref and c_ref of the VLM; the carry-through boxes inside a body count as body lift"}
    if abs(CL) > 1e-12:
        wb["x_ac"] = _num(x_ref - Cm / CL * c_ref)
    out.summary["wing_body"] = wb
    out.log(f"  wing-body (zona6, k = 0, {bp.n} body panels, {int(interior.sum())} carry-through boxes, "
            f"{time.perf_counter() - t0:.2f} s): CL_alpha {CL:.5g} /rad (body {r['L_body'] / S:.5g}, exposed wing "
            f"{r['L_wing'] / S:.5g}); DLM wing alone {CLw:.5g}; Cm_alpha {Cm:.5g} (wing alone {Cmw:.5g})")
    return wb


def route_aero(out, v, base):
    """Static aerodynamics of the rigid planform with the steady vortex-lattice method (horseshoe vortices on the
    box quarter chords, Prandtl-Glauert): load case ``alpha`` + ``deflections`` + the jig shape (incidenceN /
    twistN / airfoilN and the global ``airfoil``; CL0, Cm0, zero-lift angle, CDi at CL = 0, per surface) ->
    dCp, CL, CDi (Trefftz plane), CD = cd0 + CDi, Cm, roll, span load and, with a dynamic pressure, the forces;
    derivatives per degree; optional incidence sweep ``alphas`` (lift curve, drag polar).  The structure, when
    given, only supplies the planform: no spline, no elastic modes."""
    if v.get("mode") == "heating":
        from .heating_routes import route_heating
        return route_heating(out, v, base)
    from ..aero.gaf import AeroModel, GAFTable, rigid_aero_modes
    from ..aero.uvlm import trefftz_drag
    from ..aero.vlm import steady_aic
    from .vlm_routes import _reference, reference_surface, s_ref_basis
    v = dict(v, aero_method="dlm")            # flat lifting surfaces; never the zona6 body panels
    case = build_case(v, base, with_controls=True, need_modes=False, log=out.log)
    if case.mach >= 1.0:
        raise ValueError("the steady VLM is subsonic: mach must be < 1")
    write_aero_mesh(out, case)
    out.stage("Steady aerodynamics")
    mesh = case.mesh
    t0 = time.perf_counter()
    gam = mesh.gamma
    D0 = steady_aic(mesh, case.mach, mesh.colloc, np.stack([np.zeros_like(gam), -np.sin(gam), np.cos(gam)], 1))
    S, c_ref, x_ref = _reference(mesh, v)
    modes = case.modes + rigid_aero_modes(mesh, x_ref, ("alpha",))
    tab = AeroModel(mesh, modes, case.mach, case.bref, aic_provider=lambda k: D0).table([0.0], gust=False)
    col = {nm: i for i, nm in enumerate(tab.names)}
    cpa = np.real(tab.cp[0])                                   # (N, columns) per rad of alpha / control
    airfoil = str(v.get("airfoil", "flat") or "flat").lower()
    from .builder import airfoil_words
    airfoil_said = airfoil_words(v)                    # with the airfoilN of the surfaces, for the summary
    # jig shape (incidence + twist - dz_c/dx per box, built from incidenceN / twistN / airfoilN / airfoil):
    # w/U = -jig_slope on every box (no cos(dihedral): the angle is taken in the plane of the surface, so a fin
    # keeps its full toe / camber).  The global airfoil is already in mesh.jig_slope for FLAAP-built surfaces.
    from ..aero.gaf import jig_normalwash
    from ..geometry import jig_parts
    w_jig = jig_normalwash(mesh)
    jig_off = mesh.symmetry == "antisymmetric" and (w_jig is not None or airfoil not in ("", "flat", "none", "0"))
    if jig_off:                               # a symmetric jig loads the symmetric half model only
        from .trim_routes import JIG_ANTISYMMETRIC_NOTE
        out.log("  NOTICE: " + JIG_ANTISYMMETRIC_NOTE)
        out.summary["jig_shape_note"] = JIG_ANTISYMMETRIC_NOTE
        w_jig = None
    parts = jig_parts(mesh) if w_jig is not None else None
    camber = None
    if w_jig is None and not jig_off and airfoil not in ("", "flat", "none", "0"):
        # fixed box mesh (demo_aircraft / legacy): the global mean line on the strips, fins and bodies flat
        try:
            camber = tsd_camber(airfoil)
        except ValueError:
            raise ValueError(f"airfoil {airfoil!r}: give flat or a NACA 4-digit code (naca2412 / naca24)") from None
        if camber is not None:
            # mean line "up" on every strip: the sign of a left surface drawn root -> tip (normal down)
            w_jig = _camber_slope(mesh, camber) * np.where(mesh.normal[:, 2] < -0.5, -1.0, 1.0)
            parts = {"angle": np.zeros(mesh.n), "camber": -w_jig}
            out.log(f"  airfoil {airfoil}: fixed box mesh, mean line on the strips (body plates and fins flat)")
    has_jig = w_jig is not None
    cp_jig = np.linalg.solve(D0, w_jig) if has_jig else np.zeros(mesh.n)
    cp_cam = np.linalg.solve(D0, -parts["camber"]) if parts is not None and np.any(parts["camber"]) else None
    cp_ang = np.linalg.solve(D0, -parts["angle"]) if parts is not None and np.any(parts["angle"]) else None
    if airfoil.startswith("naca") and len(airfoil) == 8 and airfoil[6:].isdigit() and int(airfoil[6:]):
        out.log(f"  airfoil {airfoil}: mean line NACA {airfoil[4:6]}xx in the boundary condition; the thickness "
                f"{int(airfoil[6:])} % is not modelled by the VLM (thin lifting surface)")
    cd0 = float(v.get("cd0", 0.0))
    out.log(f"steady VLM (horseshoe vortices, Prandtl-Glauert beta = {math.sqrt(1 - case.mach ** 2):.4f}, "
            f"M = {case.mach}): {mesh.n} boxes, {len(case.controls)} controls, airfoil {airfoil_said} "
            f"({time.perf_counter() - t0:.2f} s)")
    nz = mesh.normal[:, 2]
    A = mesh.area
    strips = [idx for _, idx in mesh.strips()]
    edges = [(mesh.A[idx[0]], mesh.B[idx[0]], int(mesh.surface_id[idx[0]])) for idx in strips]
    width = np.array([2 * float(mesh.e[idx[0]]) for idx in strips])
    on_ref = np.isin(mesh.surface_id, reference_surface(mesh))   # S, span, AR of the reference wing (not + tail)
    span_half = float(sum(w for w, idx in zip(width, strips) if on_ref[idx[0]]))
    full = mesh.symmetry in ("symmetric", "antisymmetric")
    AR = (2 * span_half) ** 2 / (2 * S) if full else span_half ** 2 / S
    anti = mesh.symmetry == "antisymmetric"
    yw = mesh.corners[on_ref][:, :, 1]
    span_full = float(np.ptp(yw)) if mesh.symmetry == "none" else 2.0 * float(np.abs(yw).max())
    out.summary.update({"aero_method": "vlm", "mach": case.mach, "s_ref": _num(S),
                        "s_ref_basis": s_ref_basis(mesh), "c_ref": _num(c_ref),
                        "x_ref": _num(x_ref), "span": _num(span_full), "aspect_ratio": _num(AR),
                        "symmetry": mesh.symmetry, "airfoil": airfoil_said, **({} if mesh.ground_z is None else
                            {"ground_height": _num(-mesh.ground_z)}), "n_boxes": int(mesh.n)})
    if case.controls:
        out.summary["controls"] = list(case.controls)

    def coeffs(cp, drag=True):
        Fz = cp * A * nz                                       # lift per box / q
        CL = float(Fz.sum() / S)
        Cm = float(-(Fz * (mesh.force_point[:, 0] - x_ref)).sum() / (S * c_ref))
        CDi = None
        if drag:
            g = np.array([float((0.5 * mesh.chord[idx] * cp[idx]).sum()) for idx in strips])   # Gamma / U
            CDi = float(trefftz_drag(edges, g, mesh.symmetry, ground_z=mesh.ground_z) / S)
        return Fz, CL, Cm, CDi

    def roll_coef(Fz):                                     # whole-wing Cl (positive right wing down)
        r = float(-(Fz * mesh.force_point[:, 1]).sum())
        return r / (S * span_full) if mesh.symmetry == "none" else 2.0 * r / (2.0 * S * span_full)

    # derivatives: incidence, camber and every control
    der = {}
    if not anti:                                           # an antisymmetric incidence is not a flight condition
        _, CLa, Cma, _ = coeffs(cpa[:, col["alpha"]], drag=False)
        der = {"CL_alpha_per_deg": _num(math.radians(CLa)), "CL_alpha_per_rad": _num(CLa),
               "Cm_alpha_per_deg": _num(math.radians(Cma))}
        if abs(CLa) > 1e-12:
            der["x_ac"] = _num(x_ref - Cma / CLa * c_ref)
        if has_jig:
            _, CL0, Cm0, CDi0 = coeffs(cp_jig)
            if cp_cam is not None:
                _, CLc, Cmc, _ = coeffs(cp_cam, drag=False)
                der.update({"CL0_camber": _num(CLc), "Cm0_camber": _num(Cmc)})
            if cp_ang is not None:
                _, CLt, Cmt, _ = coeffs(cp_ang, drag=False)
                der.update({"CL0_twist": _num(CLt), "Cm0_twist": _num(Cmt)})
            der.update({"CL0": _num(CL0), "Cm0": _num(Cm0)})
            jig_sum = {"CL0": _num(CL0), "Cm0": _num(Cm0), "CDi_alpha0": _num(CDi0),
                       "note": "jig shape (incidenceN / twistN / airfoilN) at alpha 0 and zero deflections; "
                               "CL0_twist = incidence + twist part, CL0_camber = mean-line part"}
            if abs(CLa) > 1e-12:
                a0 = -CL0 / CLa
                der["alpha_zero_lift_deg"] = _num(math.degrees(a0))
                _, CLz, Cmz, CDiz = coeffs(cp_jig + cpa[:, col["alpha"]] * a0)
                jig_sum.update({"alpha_zero_lift_deg": _num(math.degrees(a0)), "Cm_zero_lift": _num(Cmz),
                                "CDi_zero_lift": _num(CDiz)})
                out.log(f"  jig shape: CL0 = {CL0:.5f}, Cm0 = {Cm0:.5f}, zero-lift alpha = {math.degrees(a0):.4f} "
                        f"deg, CDi at CL = 0: {CDiz:.3e} (nonzero when the twist / camber varies along the span)")
            out.summary["jig"] = jig_sum
            if anti:
                out.log("  symmetry antisymmetric: the image half carries the opposite jig shape (an antisymmetric "
                        "twist / camber)")
    for c in case.controls:
        Fzc, CLd, Cmd, _ = coeffs(cpa[:, col[c]], drag=False)
        if not anti:
            der[f"CL_{c}_per_deg"] = _num(math.radians(CLd))
            der[f"Cm_{c}_per_deg"] = _num(math.radians(Cmd))
        if mesh.symmetry in ("none", "antisymmetric"):
            der[f"Cl_{c}_per_deg"] = _num(math.radians(roll_coef(Fzc)))
    out.summary["derivatives"] = der
    out.log("  derivatives: " + ", ".join(f"{k} {x:.5g}" for k, x in der.items() if x is not None))
    _wing_body_steady(out, v, mesh, case.mach, S, c_ref, x_ref, base)

    alpha = float(v.get("alpha", 0.0))
    dfl = deflections(v, case.controls)
    x_ctrl = np.zeros(len(tab.names))
    for c, d in dfl.items():
        x_ctrl[col[c]] = math.radians(d)
    cp_ctrl = cpa @ x_ctrl + cp_jig                         # deflections + jig shape, no incidence

    def load(a_deg):
        return cp_ctrl + cpa[:, col["alpha"]] * math.radians(a_deg)

    if "elastica_ei" in v:
        from ..structures.elastica import report
        report(out, case, v, D0 @ cp_ctrl)
    cp_lc = load(alpha)
    jig_cols = ([("camber", cp_cam)] if cp_cam is not None else []) + (
        [("twist", cp_ang)] if cp_ang is not None else [])
    if len(jig_cols) == 2:
        jig_cols.append(("jig", cp_jig))
    names = ["load case", "alpha"] + list(case.controls) + [n for n, _ in jig_cols]
    cols = [cp_lc, cpa[:, col["alpha"]]] + [cpa[:, col[c]] for c in case.controls] + [c for _, c in jig_cols]
    write_cp(out, GAFTable(np.array([0.0]), np.zeros((1, len(names), len(names))), None, case.mach, case.bref,
                           names, np.stack(cols, 1)[None].astype(complex)),
             "Steady VLM dCp: load case, then per rad of alpha / control"
             + (" and the jig shape at alpha 0 (" + ", ".join(n for n, _ in jig_cols) + ")" if jig_cols else ""))
    Fz, CL, Cm, CDi = coeffs(cp_lc)
    if len(mesh.surfaces) > 1 or has_jig:                 # contributions of each surface (on S_ref, c_ref)
        per = {}
        Fz0 = cp_jig * A * nz
        Fza = cpa[:, col["alpha"]] * A * nz
        for k, sf in enumerate(mesh.surfaces):
            m_ = mesh.surface_id == k
            if not m_.any():
                continue
            arm = mesh.force_point[m_, 0] - x_ref
            d = {"CL": _num(float(Fz[m_].sum() / S)), "Cm": _num(float(-(Fz[m_] * arm).sum() / (S * c_ref)))}
            if not anti:
                d["CL_alpha_per_deg"] = _num(math.radians(float(Fza[m_].sum() / S)))
            if has_jig:
                d["CL0"] = _num(float(Fz0[m_].sum() / S))
                d["Cm0"] = _num(float(-(Fz0[m_] * arm).sum() / (S * c_ref)))
            per[str(sf.name)] = d
        out.summary["per_surface"] = per
        out.log("  per surface (on S_ref, c_ref; load case): " + "; ".join(
            f"{n} CL {d['CL']:.5f} Cm {d['Cm']:.5f}" + (f" CL0 {d['CL0']:.5f}" if "CL0" in d else "")
            for n, d in per.items()))
    CD = cd0 + CDi
    lc = {"alpha_deg": alpha, "deflections_deg": dfl or None, "airfoil": airfoil_said, "CL": _num(CL),
          "CDi": _num(CDi), "cd0": cd0, "CD": _num(CD), "Cm": _num(Cm)}
    if abs(CDi) > 1e-12 and not anti:
        lc["span_efficiency"] = _num(CL ** 2 / (math.pi * AR * CDi))
    if abs(CD) > 1e-12 and not anti:
        lc["L_over_D"] = _num(CL / CD)
    if mesh.symmetry == "none":
        lc["Cl_roll"] = _num(roll_coef(Fz))
        lc["note"] = "Cl_roll positive right wing down, about the x axis through y = 0, on S x span"
    elif anti:
        lc["Cl_roll"] = _num(roll_coef(Fz))
        lc["note"] = ("symmetry antisymmetric: the image half is deflected the other way (aileron pair); CL and Cm "
                      "of the modelled half, Cl_roll of the whole wing on 2 S x span (net lift and pitch are zero)")
    else:
        lc["note"] = f"symmetry {mesh.symmetry}: S = half area, coefficients = whole-wing values"
    lc["drag_note"] = ("CDi: induced drag in the Trefftz plane (VLM); CD = cd0 + CDi with cd0 the given profile "
                       "drag (the VLM has no viscous / thickness drag)")
    if "velocity" in v:
        rho = density(v)
        U = float(v["velocity"])
        q = 0.5 * rho * U ** 2
        Sf = 2.0 * S if full else S                          # forces of the whole wing / aircraft
        lc.update({"velocity": U, "density": _num(rho), "q": _num(q)})
        if not anti:
            lc.update({"s_force": _num(Sf), "lift_N": _num(q * Sf * CL), "induced_drag_N": _num(q * Sf * CDi),
                       "drag_N": _num(q * Sf * CD), "pitch_moment_Nm": _num(q * Sf * c_ref * Cm)})
            if full:
                lc["force_note"] = "forces and moments of both halves (2 x the modelled half area)"
        if "Cl_roll" in lc:
            lc["roll_moment_Nm"] = _num(q * (2.0 * S if anti else S) * span_full * lc["Cl_roll"])
    out.summary["load_case"] = lc
    out.log(f"  load case alpha = {alpha:g} deg" + "".join(f", {c} = {d:g} deg" for c, d in dfl.items())
            + f": CL = {CL:.5f}, CDi = {CDi:.6f}, CD = {CD:.6f}, Cm = {Cm:.5f}"
            + (f", Cl_roll = {lc['Cl_roll']:.5f}" if "Cl_roll" in lc else "")
            + (f", lift = {lc['lift_N']:.5g} N, drag = {lc['drag_N']:.5g} N" if "lift_N" in lc else ""))
    ys = np.array([float(mesh.force_point[idx, 1].mean()) for idx in strips])
    cstrip = np.array([float(mesh.chord[idx].sum()) for idx in strips])
    lstrip = np.array([float(Fz[idx].sum()) for idx in strips]) / width            # cl c
    if "alphas" in v and not anti:
        a3 = v["alphas"]
        al = np.linspace(float(a3[0]), float(a3[1]), int(a3[2]))
        sw = np.array([coeffs(load(a))[1:] for a in al], float)                    # CL, Cm, CDi
        CLs, Cms, CDis = sw[:, 0], sw[:, 1], sw[:, 2]
        out.data("aero_sweep", {"alpha_deg": jlist(al), "CL": jlist(CLs), "CDi": jlist(CDis),
                                "CD": jlist(cd0 + CDis), "Cm": jlist(Cms), "cd0": cd0,
                                "deflections_deg": dfl or None, "airfoil": airfoil_said},
                 "aero_sweep", "Steady VLM incidence sweep")
        out.summary["sweep"] = {"alphas": jlist(al), "CL_min": _num(CLs.min()), "CL_max": _num(CLs.max()),
                                "CD_min": _num((cd0 + CDis).min())}
        if v.get("plots", True):
            write_curves(out, "aero_lift", al, {"CL": CLs, "Cm": Cms}, "Lift and pitching moment (steady VLM)",
                         "alpha [deg]", "coefficient")
            write_curves(out, "aero_drag", al, {"CDi (Trefftz)": CDis, "CD = cd0 + CDi": cd0 + CDis},
                         "Drag (steady VLM + cd0)", "alpha [deg]", "CD")
            o = np.argsort(CLs)
            ell = CLs ** 2 / (math.pi * AR)
            write_curves(out, "aero_polar", CLs[o], {"CD = cd0 + CDi": (cd0 + CDis)[o],
                                                     "cd0 + CL^2/(pi A) (e = 1)": (cd0 + ell)[o]},
                         "Drag polar (steady VLM + cd0)", "CL", "CD")
    if v.get("plots", True):
        o = np.argsort(ys)
        write_curves(out, "aero_spanload", ys[o], {"cl c / c_ref": lstrip[o] / c_ref,
                                                   "local cl": lstrip[o] / cstrip[o]},
                     "Span load (steady VLM, load case)", "y [m]", "cl c / c_ref, cl",
                     meta={"alpha_deg": alpha, "deflections": dfl})
        if has_jig:                                       # span load of the jig shape alone
            curves = {"alpha 0": np.array([float((cp_jig * A * nz)[idx].sum()) for idx in strips]) / width}
            if "alpha_zero_lift_deg" in der and not anti:
                cz = cp_jig + cpa[:, col["alpha"]] * math.radians(der["alpha_zero_lift_deg"])
                curves["zero lift"] = np.array([float((cz * A * nz)[idx].sum()) for idx in strips]) / width
            write_curves(out, "aero_spanload_jig", ys[o], {f"cl c / c_ref, {n}": c[o] / c_ref
                                                           for n, c in curves.items()},
                         "Span load of the jig shape (twist / incidence / camber; steady VLM)", "y [m]",
                         "cl c / c_ref")
        plt = _plt()
        from matplotlib.collections import PolyCollection
        fig, ax = plt.subplots(figsize=(7, 4))
        pcol = PolyCollection(mesh.corners[:, :, :2], array=cp_lc, cmap="RdBu_r", edgecolor="none")
        lim = float(np.abs(cp_lc).max()) or 1.0
        pcol.set_clim(-lim, lim)
        ax.add_collection(pcol); ax.autoscale(); ax.set_aspect("equal"); fig.colorbar(pcol, ax=ax, label="dCp")
        ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
        ax.set_title(f"Steady VLM dCp, alpha = {alpha:g} deg" + "".join(f", {c} {d:g} deg" for c, d in dfl.items())
                     + f"\nCL = {CL:.4f}, CDi = {CDi:.5f}, Cm = {Cm:.4f}", fontsize=10)
        out.savefig(fig, "aero_load_cp.png", "Steady VLM pressure of the load case")
        plot_geometry(out, case)


def route_flutter(out, v, base):
    from ..flutter import g_method, identify, k_method, pk_method, static_divergence
    from .flutter_ext import route_flutter_ext, standard_boundary, wants_ext
    if v.get("mode") == "uq":                  # Monte-Carlo flutter scatter (flaap.uq)
        from .uq_routes import route_uq
        return route_uq(out, v, base)
    if v.get("_deck_flutter"):                 # aero_deck_flutter: what the FLUTTER card of the deck set
        out.log("Flight points of the deck: " + v["_deck_flutter"]["text"])
        out.summary["deck_flight_points"] = v["_deck_flutter"]["text"]
    if wants_ext(v):                           # sweeps / damping tables / modes / parametrics / sensitivities
        return route_flutter_ext(out, v, base)
    case = build_case(v, base)
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case)
    from ..aero.gaf_io import save_table_npz
    from .aero_db import table_metadata
    save_table_npz(out.dir / "gaf_table.npz", tab, case.values.get("aero_method"), metadata=table_metadata(case, tab))
    out.file("gaf_table.npz", "gaf", "GAF table (numpy)")
    write_cp(out, tab)
    if v["mode"] == "gaf":                     # the unsteady aerodynamics of the flutter task, no solution
        tab.write_text(str(out.dir / "gaf_table.txt")); out.file("gaf_table.txt", "text", "GAF table (text)")
        out.summary.update({"aero_method": v.get("aero_method"), "nk": int(tab.k.size), "kmax": _num(tab.k.max()),
                            "mach": case.mach, "bref": case.bref,
                            "Q0_diag": jlist(np.real(np.diag(tab.Q[0])), 5)})
        if v.get("plots", True):
            out.stage("Figures")
            plot_cp(out, case, tab)
            if tab.k.size > 1:
                plot_gaf(out, tab)
            plot_modes(out, case)
        return
    rho = density(v)
    V = velocity_range(v)
    methods = list(v.get("methods", ["pk"])) if v["mode"] == "all" else [v["mode"]]
    if isinstance(v.get("methods"), str):
        methods = [v["methods"]]
    out.summary["density"] = rho
    if case.extra.get("hinge"):
        out.summary["hinge_dof"] = {h["name"]: {k: _num(h[k]) for k in ("I_h", "S_h", "K_h", "f_hz", "zeta")}
                                    for h in case.extra["hinge"]}
    results = {}
    if len(methods) > 1:
        out.progress(0, len(methods), "flutter methods")
    for m in methods:
        t0 = time.perf_counter()
        if m == "pk":
            r = pk_method(case.M, case.K, tab, rho, V, C=case.C())
        elif m == "k":
            r = k_method(case.M, case.K, tab, rho)
            if np.any(case.C() != 0):
                r.diagnostics.append("K-method uses zero physical structural damping: the configured viscous "
                                     "damping is not included in this method. Use PK or p to evaluate it; "
                                     "do not compare this zero-damping boundary with a damped PK/p boundary")
        elif m == "p":
            sysm = _system(case, tab, out=out, flutter_p=True)
            r = sysm.flutter(V, rho)
            r.static_div = static_divergence(case.K, tab, rho)     # the p method tracks structural roots only
        elif m == "g":
            r = g_method(case.M, case.K, tab, rho, V, C=case.C())
        else:
            raise ValueError(f"unknown flutter method {m!r}")
        identify(r)
        if m == "p":                               # RFA quality gate: crossings the PK equation does not have
            from .flutter_ext import rfa_artefact_check
            rfa_artefact_check(out, r, case, tab, rho, rfa=getattr(sysm, "rfa", None))
        out.log(f"{m}: {time.perf_counter() - t0:.1f} s")
        write_flutter(out, r, case, tab=tab)
        standard_boundary(out, m, r, case, tab, rho)            # Newton boundary of the critical point
        results[m] = r
        if len(methods) > 1:
            out.progress(len(results), len(methods), "flutter methods")
    crit = [c for c in (r_.critical() for r_ in results.values()) if c is not None]
    if crit:
        _tsd_static_q_note(out, v, rho, min(c.velocity for c in crit))
    # K-method velocities are results of the k sweep, not a prescribed flight-speed grid.
    _flutter_divergence(out, case, tab, rho, r.V if v["mode"] == "k" else V, results)
    if v.get("plots", True):
        out.stage("Figures")
        plot_modes(out, case)
        plot_cp(out, case, tab)


def _flutter_divergence(out, case, tab, rho, V, results=None):
    """Static divergence from the k = 0 GAFs (K eta = q Re Q(0) eta), the ONE divergence definition of the flutter
    route: ``V_divergence`` is the lowest positive real root (flutter.static_divergence, the same function that
    adds the ``static`` divergence points to the method results).  A PK branch that turns overdamped splits into
    two real roots and tracks only one of them, so a divergence there can be invisible in the V-g curves; the
    aperiodic sweep crossings of each method are logged as a cross-check with their difference.  A table without
    k = 0 gives Re Q(0) by the low-k extrapolation of the GAF table (flutter.steady_gaf, the GAFs of the PK
    method's real roots); the note says so."""
    from ..flutter import static_divergence, steady_gaf
    Q0, k_low = steady_gaf(tab)
    if Q0 is None:
        return
    src = ("k = 0 GAFs" if k_low == 0.0 else
           f"GAFs extrapolated to k = 0 from the lowest tabulated k = {k_low:.4g}; add k = 0 to k_list for the exact value")
    n = case.M.shape[0]
    if np.linalg.cond(np.asarray(case.K, float)) > 1e12:
        out.summary["V_divergence"] = None
        out.log("static divergence (k = 0 GAFs): not defined - K is singular (free-free / rigid-body modes), "
                "there is no restrained static problem")
        return
    sd = static_divergence(case.K, tab, rho)
    qd = sd["q"] if sd else None
    vd = math.sqrt(2 * qd / rho) if qd else None
    out.summary["V_divergence"] = _num(vd) if vd else None
    if vd is None:
        out.log(f"static divergence ({src}): none")
        return
    out.log(f"static divergence ({src}, lowest root of det(K - q Re Q(0)) = 0): q_D = {qd:.6g} Pa, "
            f"V_D = {vd:.4f} m/s at rho {rho:.6g} kg/m^3 (this is V_divergence)")
    for m, r in (results or {}).items():
        sw = sorted((p for p in r.points if p.kind == "divergence" and getattr(p, "source", "sweep") != "static"),
                    key=lambda p: p.velocity)
        if sw:
            out.log(f"  cross-check ({m}): first aperiodic sweep crossing V = {sw[0].velocity:.4f} m/s "
                    f"({100 * (sw[0].velocity / vd - 1):+.2f} % vs V_D; read-off between sweep speeds)")
        elif any(getattr(p, "source", "") == "static" for p in r.points):
            out.log(f"  cross-check ({m}): no aperiodic sweep crossing near V_D (the branch follows the stable real "
                    "root or V_D lies outside the sweep); the static point is reported in its crossings")
    vmin = float(np.nanmin(V)) if np.size(V) else float("nan")
    if np.size(V):
        vmax = float(np.nanmax(V))
        inside = vmin <= vd <= vmax
        out.summary["divergence_in_range"] = bool(inside)
        where = "inside" if inside else ("below" if vd < vmin else "above")
        extra = ("" if inside or vd < vmin else
                 f"; {vd / vmax:.3g} times the highest analysed speed: no divergence occurs at the analysed speeds, and "
                 "the number assumes that the aerodynamics of the analysis Mach number still hold at that speed")
        out.summary["divergence_note"] = (
            f"V_divergence = {vd:.6g} m/s is {where} the analysed speed range {vmin:.6g} .. {vmax:.6g} m/s "
            f"(divergence_in_range {'true' if inside else 'false'}){extra}; it is the lowest root of "
            "det(K - q Re Q(0)) = 0 and is kept as computed"
            + ("" if k_low == 0.0 else f" (Re Q(0) from the {src})"))
    if vd < vmin:
        out.log(f"  warning: V_D = {vd:.4g} m/s lies BELOW the first analysed speed {vmin:.4g} m/s - the structure "
                "is already statically divergent over the whole sweep")
    _divergence_mode_outputs(out, case.values, case, case.K, Q0[:n, :n], rho)
    if vmin <= vd <= float(np.nanmax(V)):
        out.log(f"  warning: V_D = {vd:.1f} m/s lies inside the analysed speeds - a branch that becomes an aperiodic "
                "(real-root, f = 0) pair hides it in the V-g plot; treat V_D as a stability limit")


def _gust_x0(case) -> float:
    """x where the gust time origin sits (gust_x0, else the most upstream aero point), for Studio's gust-front
    marker."""
    try:
        return _gust_origin(case.mesh)
    except Exception:                                                   # noqa: BLE001
        return 0.0


def _gust_origin(mesh) -> float:
    from ..aero.gaf import gust_origin
    return gust_origin(mesh)


def _gust_physical(case, r) -> dict:
    """Physical response on the lifting surface: normal displacement w and acceleration at one aero box
    (w = h_c . eta, the same h the aerodynamics sees; a = h_c . eta'').  The box is the one with the largest
    elastic displacement: a free aircraft drifts as a whole in turbulence, and the largest total displacement
    would then name any box of the model."""
    try:
        names = list(case.names)
        ie = [r.labels.index(f"eta:{n}") for n in names]
        ia = [r.labels.index(f"etadd:{n}") for n in names]
    except (ValueError, AttributeError):
        return {}
    h = np.asarray(case.modes.h_c, float)                               # (N, nm)
    if h.shape[1] != len(names):
        return {}
    w = r.y[:, ie] @ h.T                                                # (nt, N)
    if not np.isfinite(w).all() or not np.abs(w).max() > 0:
        return {}
    kd = np.abs(np.diag(np.asarray(case.K, float)))
    el = kd > 1e-8 * max(float(kd.max(initial=0.0)), 1e-300)
    we = r.y[:, ie][:, el] @ h[:, el].T if el.any() else w              # without the rigid-body motion
    if not np.abs(we).max() > 0:
        we = w
    j = int(np.argmax(np.abs(we).max(axis=0)))
    a = r.y[:, ia] @ h[j]
    sname = case.mesh.surfaces[int(case.mesh.surface_id[j])].name
    tag = f"box {j + 1} {sname} y={case.mesh.colloc[j, 1]:.3g} m"          # no commas: the series line is a list
    return {f"w [m]:{tag}": w[:, j], f"a [g]:{tag}": a / 9.80665}


def route_gust(out, v, base):
    from ..nonlinear_response import ResponseDiverged
    deck_card_source(out, v, "aero_deck_gloads")
    try:
        _route_gust(out, v, base)
    except ResponseDiverged as exc:
        from .response_elements import diverged
        raise diverged(exc, "Take a lower velocity.") from None


def _route_gust(out, v, base):
    from .. import gust as G
    from .. import gust_shapes as GS                       # gust_shape / gust_direction / gust_psd
    matched = v["mode"] == "matched_filter"                 # the continuous turbulence of mode continuous + its worst gusts
    if matched:
        v = dict(v, mode="continuous", animation=False)
    case = build_case(v, base)
    from . import response_elements as RE
    nl = RE.setup(out, v, case) if v["mode"] == "discrete" else None        # nonlinearN rows
    prof = GS.setup_gust(out, v, case, base)
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case)
    sysm = _system(case, tab, out=out)
    st = _stations(v)
    if st:
        _attach_stations(out, case, sysm, tab, st, "fsm")
    mon = _attach_monitors(out, case, sysm, tab, _monitors(out, v, case, base, st))     # Nastran MONPNT1
    monset = mon["labels"] if mon else set()
    from . import response as R
    span = R.setup_span_stations(out, v, case, sysm, tab)
    spanset = span["set"] if span else set()
    V, rho = float(v["velocity"]), density(v)
    from . import initial_trim as IT
    ini = IT.run(out, v, base, case, V, rho) if v["mode"] == "discrete" else None
    if ini is not None:
        v = dict(v, loads_output=True)
    alt = float(v.get("altitude", 0.0))
    if "altitude" not in v and "density" in v and (
            (v["mode"] == "discrete" and v.get("gust_velocity") is None)
            or (v["mode"] == "continuous" and v.get("turbulence_intensity") is None and v.get("zmo") is not None)):
        # the CS-25 U_ref(h) and the EAS->TAS factor need the altitude: take the ISA altitude of this density
        from ..atmosphere import altitude_from_density
        try:
            alt = altitude_from_density(rho)
            out.log(f"gust: no altitude given -> CS-25 U_ds at the ISA altitude of density {rho:g} kg/m^3: "
                    f"h = {alt:.0f} m (give altitude to override)")
        except ValueError:
            out.log(f"  warning: density {rho:g} is outside the ISA range; CS-25 U_ds evaluated at sea level")
    if v.get("plots", True):
        plot_modes(out, case)
    C_visc, g_struct = _gust_structural(out, v, case, sysm)     # response_nodes / reaction_dofs / damping g
    n_factors = R.attach_load_factor(sysm)                      # dnz / dny of a free aircraft
    ss = (sysm if nl is None else nl.linear(sysm)).state_space(V, rho)       # elements at their outer stiffness
    outputs = [o for o in ss.outputs if not o.startswith("etad:")]
    out.summary.update({"velocity": V, "density": rho})
    fg = _gust_fg(out, v, alt)
    if v["mode"] == "discrete":
        gr = v.get("gust_gradients")
        Hs = np.linspace(*gr[:2], int(gr[2])) if gr else G.gust_gradients()
        if Hs.min() < G.H_MIN - 0.01 or Hs.max() > G.H_MAX + 0.01:
            out.log(f"  note: gust_gradients {Hs.min():.4g} .. {Hs.max():.4g} m reach outside the 14 CFR "
                    f"25.341(a)(3) range 30 .. 350 ft ({G.H_MIN:g} .. {G.H_MAX:g} m)")
        if v.get("gust_velocity") is not None:
            uds = lambda H: float(v["gust_velocity"])                     # noqa: E731
            out.log(f"gust_velocity: fixed U_ds = {uds(0):.3f} m/s TAS (CS-25 law not used)")
            out.summary["F_g_source"] = "not used (gust_velocity gives U_ds)"
        else:
            uds = lambda H: G.design_gust_velocity(H, alt, fg)              # noqa: E731
        Hs, uds = GS.gust_gradients(prof, Hs, V), GS.amplitude(prof, uds, v)   # step / table: one run
        out.summary["gust_gradients_source"] = ("given: evenly spaced from the first to the last gradient" if gr else
                                                "empty: 8 gradients spaced geometrically from 9.144 m to 106.68 m")
        out.summary["gust_gradients_sweep"] = [_num(float(h)) for h in Hs]
        _lg = max((2.0 * H if prof is None else prof.length(V, H)) for H in Hs)
        ssl, t_nl = ss, None                                                # the linear model next to the elements
        if nl is not None:
            ss = nl.response(sysm, V, rho)
            t_nl = _lg / V + max(G.post_gust_time(ss)[0], nl.record(ss))    # the same record for every gradient
        R.decay_summary(out, ssl.A, ssl.states, where="the gust response",
                        t_window=t_nl or _lg / V + G.post_gust_time(ss)[0])  # longest record of the gradient sweep
        from . import progress as _progress
        direct = None
        if str(v.get("gust_method", "rfa")).lower() == "direct":
            ss = direct = _direct_gust(out, v, sysm, ss, tab, V, rho, Hs, prof, C_visc, g_struct)
        env = G.gust_envelope(sysm, V, rho, Hs, _progress.count_calls(uds, len(Hs), "gust gradients", out) if len(Hs) > 1
                              else uds, outputs=outputs + (nl.internal() if nl else []), ss=ss, t_end=t_nl)
        lab = env["labels"]
        # user outputs (span cuts go to spanload, monitor points to monitors_gust.txt)
        main = [j for j, l in enumerate(lab) if l not in spanset and l not in monset and not (nl and l in nl.internal())]
        user_loads = [lab[j] for j in main if (".F" in lab[j] or ".M" in lab[j]) and lab[j] not in monset]
        key = (user_loads[0] if user_loads else
               span["labels"][1] if span else                                # span01.Mx: wing-root bending
               next((l for l in lab if l in ("dnz", "etadd:plunge")), lab[0]))
        shown = main if lab.index(key) in main else main + [lab.index(key)]      # with the span cut that sets H
        if getattr(case.mesh, "gust_dir", None) is not None and len(user_loads) > 1:
            # lateral / oblique gust: the first station load (Fz, vertical shear) may be ~0 -> largest peak
            pkl = {l: float(np.max(np.maximum(np.abs(env["max"][:, lab.index(l)]), np.abs(env["min"][:, lab.index(l)]))))
                   for l in user_loads}
            key = max(pkl, key=pkl.get)
        other = None                                       # elements that act differently in the two directions
        if nl is not None and nl.one_sided():
            up, down = uds, lambda H, f=uds: -f(H)
            other = G.gust_envelope(sysm, V, rho, Hs, down, outputs=lab, ss=ss, t_end=t_nl)
            if RE.peak_of(other, key) > RE.peak_of(env, key):               # refine the direction of the larger peak
                env, other, uds, back = other, env, down, up
            else:
                back = down
        nref = int(v.get("gust_refine", 3))
        if nref > 0 and len(env["H"]) > 1:
            # 14 CFR 25.341(a)(3): "a sufficient number of gust gradient distances" -> bisection around the
            # worst gradient of the key output (audit A3/U5)
            j0 = lab.index(key)
            pk0 = float(np.max(np.maximum(np.abs(env["max"][:, j0]), np.abs(env["min"][:, j0]))))
            H0 = env["critical_H"][key]
            env = G.refine_gust_envelope(ss, V, env, uds, key, rounds=nref, t_end=t_nl)
            pk1 = float(np.max(np.maximum(np.abs(env["max"][:, j0]), np.abs(env["min"][:, j0]))))
            out.log(f"gust_refine {nref}: {len(env['refined'])} more gradients around H = {H0:.4g} m; {key} "
                    f"peak {pk0:.6g} -> {pk1:.6g} ({100 * (pk1 / pk0 - 1) if pk0 else 0.0:+.3g} %), "
                    f"critical H {H0:.4g} -> {env['critical_H'][key]:.4g} m")
            out.summary["gust_refine"] = {"rounds": nref, "added": len(env["refined"]),
                                          "sweep_peak": _num(pk0), "sweep_H": _num(H0)}
        if other is not None:
            env, uds = RE.both_directions(out, G, ss, V, env, other, uds, back, key, t_nl)
        out.summary["gust_gradients_run"] = [_num(float(h)) for h in env["H"]]      # sweep + refinement, ascending
        amp = np.maximum(np.abs(env["max"]), np.abs(env["min"]))
        env_l = (G.gust_envelope(sysm, V, rho, env["H"], uds, outputs=outputs, ss=ssl, t_end=t_nl)
                 if nl is not None else None)
        amp_l = {} if env_l is None else {l: np.maximum(np.abs(env_l["max"][:, i]), np.abs(env_l["min"][:, i]))
                                          for i, l in enumerate(env_l["labels"])}
        write_curves(out, "gust_envelope", env["H"],
                     {**{lab[j]: amp[:, j] for j in shown if not lab[j].startswith("etadd")},
                      **{lab[j] + RE.LINEAR: amp_l[lab[j]] for j in main if amp_l and not lab[j].startswith("eta")}},
                     f"{prof.label} peak response vs gradient H", "H [m]", "peak |y|")
        Hc = env["critical_H"][key]
        r = G.discrete_gust(ss, V, Hc, uds(Hc), t_end=t_nl)
        if r.note:
            out.log("  warning: " + r.note)
        out.summary["post_gust_time"] = _num(float(r.t[-1]) - prof.length(V, Hc) / V)
        series = {"wg [m/s]": r.wg}
        series.update(_gust_physical(case, r))
        series.update({l: r.y[:, r.labels.index(l)] for l in outputs if l not in spanset or l == key})   # key: also a span cut
        units = None
        if nl is not None:
            ev = dict(ss.info)                             # of this run
            r1 = G.discrete_gust(ssl, V, Hc, uds(Hc), t_end=t_nl, dt=float(r.t[1] - r.t[0]))
            series.update({k + RE.LINEAR: y for k, y in _gust_physical(case, r1).items()})
            series.update({lab[j] + RE.LINEAR: r1.y[:, r1.labels.index(lab[j])] for j in main
                           if not lab[j].startswith("eta")})
            own = nl.series(ev["deflection"], ev["force"], np.stack(
                [r1.y[:, r1.labels.index(f"eta:{n}")] for n in sysm.names[:sysm.ns]], axis=1), r1.t)
            series.update(own)
            units = nl.units()
            nl.gust_report(out, sysm.K, r, own, ev["events"], prof.length(V, Hc) / V, env, nl.linear(sysm, "gap")
                           .state_space(V, rho), R)
            out.summary["peak_linear"] = {lab[j]: _num(amp_l[lab[j]].max()) for j in main}
        from ..io.structural_recovery import write_structural
        write_structural(out, case, "gust", response=r)
        write_timehist(out, "gust", r.t, series, prof.title(Hc, r.Uds) + (", nonlinear elements" if nl else ""),
                       {"H": Hc, "Uds": r.Uds, "V": V, "x_gust0": _gust_x0(case), "critical_output": key}, units)
        if nl is not None and v.get("plots", True):
            nl.figure(out, own)
        _pk = [l for l in user_loads if l in r.labels]
        if key in r.labels and key not in _pk:
            _pk.append(key)
        R.record_peak_report(out, r.t, {l: r.y[:, r.labels.index(l)] for l in _pk}, _pk)
        if mon:
            _write_monitors(out, "gust", mon, t=r.t, get=lambda l: r.y[:, r.labels.index(l)],
                            stats={l: {"envelope_max": float(env["max"][:, i].max()),
                                       "envelope_min": float(env["min"][:, i].min()),
                                       "critical_H": float(env["critical_H"][l])}
                                   for i, l in enumerate(lab) if l in monset},
                            note=f"statistics: max / min over every gradient H and the H of the extreme; peaks: "
                                 f"the time history of H = {Hc:.4g} m (timehist_gust.txt, critical for {key})",
                            meta={"H": float(Hc), "Uds": float(r.Uds), "V": V})
        rows = ["label, H_critical [m], max, min"]
        for j in shown:
            l = lab[j]
            rows.append(f"{l}, {env['critical_H'][l]:.2f}, {env['max'][:, j].max():.6e}, {env['min'][:, j].min():.6e}")
        (out.dir / "gust_envelope.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")
        out.file("gust_envelope.csv", "text", "Gust envelope")
        out.summary["critical_H"] = {lab[j]: _num(env["critical_H"][lab[j]]) for j in shown}
        out.summary["critical_output"] = key
        out.summary["peak"] = {lab[j]: _num(amp[:, j].max()) for j in shown}
        for l in n_factors:
            j = lab.index(l)
            out.summary[l + "_max"], out.summary[l + "_min"] = _num(env["max"][:, j].max()), _num(env["min"][:, j].min())
        out.log("\n".join(rows))
        _gust_spanload(out, v, case, r, env, span, Hc, key, st, prof=prof)
        R.add_loads_basis(out.summary, "gust")
        if v.get("loads_output"):                     # net / correlated loads (flaap.loads_net)
            from ..loads_net import gust_net_loads
            nlk = {"initial": ini, "direct": direct, **({} if nl is None else {"respond": lambda s: nl.response(s, V, rho), "t_end": t_nl})}
            if v.get("loads_all_gradients"):
                for j, hj in enumerate(np.unique(env["H"])):
                    if hj != Hc:
                        gust_net_loads(out, v, case, sysm, tab, st, V, rho, float(hj), uds(hj),
                                       profile=prof, suffix=f"_H{j+1:03d}", **nlk)
            gust_net_loads(out, v, case, sysm, tab, st, V, rho, Hc, uds(Hc), profile=prof, **nlk)
        if v.get("element_stress"):                   # every element over all gradients (flaap.stress_history)
            from ..stress_history import gust as gust_stress
            out.stage("Element stresses")
            gust_stress(out, v, case, sysm, tab, V, rho, env["H"], uds, prof, ini, direct)
    else:
        R.decay_summary(out, ss.A, ss.states, where="the gust response",
                        t_window=float(v.get("turbulence_duration", 10.0)))     # the realisation
        L = float(v.get("turbulence_length", 762.0))
        res = _turbulence_stats(out, v, sysm, ss, tab, V, rho, L, outputs, C_visc, g_struct)
        psd = np.asarray(res["psd"])
        main = [j for j, l in enumerate(res["labels"]) if l not in spanset and l not in monset]
        if mon:
            from ..gust import cs25_usigma as _usr
            _us = (float(v["turbulence_intensity"]) if v.get("turbulence_intensity") is not None
                   else GS.ACTIVE_PSD.rms if GS.ACTIVE_PSD is not None
                   else _usr(alt) * float(out.summary.get("F_g", 1.0)))
            _write_monitors(out, "turbulence", mon,
                            stats={l: {"A_bar": float(np.atleast_1d(res["Abar"])[j]),
                                       "N0": float(np.atleast_1d(res["N0"])[j]),
                                       "design_increment": float(np.atleast_1d(res["Abar"])[j]) * _us}
                                   for j, l in enumerate(res["labels"]) if l in monset},
                            note="A_bar = RMS per 1 m/s gust RMS, N0 = zero-crossing rate [1/s], design_increment "
                                 "= A_bar U_sigma (the realisation in timehist_turbulence.txt also holds the "
                                 "monitor outputs)", meta={"U_sigma": _us, "L": L})
        write_curves(out, "turbulence_psd", res["omega"], {res["labels"][j]: psd[:, j] for j in main},
                     f"Output PSD for unit-sigma {GS.spectrum_name(v)} turbulence", "omega [rad/s]", "PSD", logy=True)
        Abar = np.atleast_1d(res["Abar"])
        out.summary["A_bar"] = {res["labels"][j]: _num(Abar[j]) for j in main}
        out.summary["N0"] = {res["labels"][j]: _num(np.atleast_1d(res["N0"])[j]) for j in main}
        out.summary["N0_hz"] = dict(out.summary["N0"])        # same numbers under the ASE name (N0_closed_hz)
        out.summary["N0_unit"] = ("1/s = Hz: mean zero-crossing rate N0 = sqrt(m2/m0)/(2 pi) of the output, "
                                  "m_k = int omega^k PSD d omega (ASE turbulence: N0_open_hz / N0_closed_hz)")
        out.log("output RMS per 1 m/s of gust RMS: "
                + "; ".join(f"{k} {x:.4g}" for k, x in out.summary["A_bar"].items() if x is not None))
        if GS.ACTIVE_PSD is not None:                  # gust_psd table / deck: RMS for the table as given
            srms = GS.ACTIVE_PSD.rms
            out.summary["rms"] = {res["labels"][j]: _num(Abar[j] * srms) for j in main}
            out.summary["rms_note"] = (f"rms = A_bar x gust_psd_rms ({srms:.6g} m/s): RMS of each output for the "
                                       f"gust PSD table as given ({GS.ACTIVE_PSD.source}), integrated over "
                                       "the turbulence frequency lines")
            out.log("output RMS for the gust PSD table: "
                    + "; ".join(f"{k} {x:.6g}" for k, x in out.summary["rms"].items() if x is not None))
        if matched:
            from .gust_mf import matched_outputs
            matched_outputs(out, v, ss, V, _u_sigma(out, v, alt), res, span, monset, st)
            R.add_loads_basis(out.summary, "turbulence")
            return
        _turbulence_response(out, v, case, ss, V, alt, L, res, span, outputs, st)
        R.add_loads_basis(out.summary, "turbulence")
        if v.get("loads_output"):                     # net / correlated loads (flaap.loads_net)
            from ..loads_net import turbulence_net_loads
            turbulence_net_loads(out, v, case, sysm, tab, st, V, rho, L, spectrum=GS.spectrum(v), lines=res.get("lines"))
        if v.get("element_stress"):
            from ..stress_history import turbulence as turbulence_stress
            out.stage("Element stresses")
            turbulence_stress(out, v, case, sysm, tab, V, rho, L, GS.spectrum(v), _u_sigma(out, v, alt), lines=res.get("lines"))


def _direct_gust(out, v, sysm, ss, tab, V, rho, Hs, prof, C_visc, g):
    """``gust_method direct``: the discrete gust on the tabulated GAFs (:class:`flaap.gust.DirectGust`)."""
    from .. import gust as G
    from ..errors import InputError
    if tab is None or tab.Qg is None:
        raise InputError("gust_method direct needs the GAF table with its gust column", field_name="gust_method")
    interp = str(v.get("gaf_interp", "cubic")).lower()
    try:
        d = G.DirectGust(sysm, ss, V, rho, tab, Hs, g=g, interp=interp, C=C_visc,
                         shape=None if prof.shape == "1-cos" else prof)
    except ValueError as e:
        raise InputError(str(e), field_name="gust_method", hint="gust_method rfa") from None
    out.summary.update({"gust_method": "direct", "gaf_interp": interp, "gust_fourier_period_s": _num(d.T),
                        "gust_frequency_lines": int(d.om.size), "gust_frequency_max_hz": _num(d.om[-1] / (2 * np.pi))})
    out.log(f"gust_method direct: tabulated GAFs ({interp} in k) and the discrete Fourier transform: {d.om.size} lines up to "
            f"{d.om[-1] / (2 * np.pi):.4g} Hz, period {d.T:.4g} s, time step {d.dt:.3g} s")
    if d.note:
        out.log("  warning: " + d.note)
    kmax = float(tab.k.max())
    w = np.sum(np.abs(d.H) ** 2, axis=0) if d.H.size else np.zeros(0)
    if d.om[-1] * tab.bref / V > kmax * (1 + 1e-9) and w.size:
        out.log(f"  note: the lines reach k = {d.om[-1] * tab.bref / V:.4g}; above the last tabulated k = {kmax:g} Q(k) is held")
    return d


def _u_sigma(out, v, alt) -> float:
    """Design turbulence intensity: ``turbulence_intensity``, the RMS of a tabulated PSD, or 14 CFR 25.341(b)(3)."""
    from .. import gust as G
    from .. import gust_shapes as GS
    if v.get("turbulence_intensity") is not None:
        out.summary["F_g_source"] = "not used (turbulence_intensity gives U_sigma)"
        us, src = float(v["turbulence_intensity"]), "turbulence_intensity"
    elif GS.ACTIVE_PSD is not None:           # gust_psd table / deck: U_sigma = the table's own RMS
        us, src = GS.ACTIVE_PSD.rms, "gust_psd table RMS"
        out.summary["F_g_source"] = "not used (gust_psd table: U_sigma = the RMS of the table)"
    else:                                     # U_sigma = U_sigma_ref F_g (audit A3/U5)
        usr = G.cs25_usigma(alt)
        us, src = usr * float(out.summary.get("F_g", 1.0)), f"CS-25.341(b) U_sigma_ref at h = {alt:.0f} m x F_g"
        out.summary["U_sigma_ref"] = _num(usr)
    out.summary["U_sigma"] = _num(us)
    out.summary["U_sigma_source"] = src
    return us


def _gust_structural(out, v, case, sysm):
    """Gust route: node displacements (``response_nodes`` / ``response_dofs``) and constraint forces
    (``reaction_dofs``) as output groups of ``sysm``, and the structural damping ``structural_damping_g``.

    Returns ``(C, g)``: the viscous damping matrix without ``g`` (for the frequency response, where ``g`` enters
    as ``K (1 + i g)``) and ``g``.  With ``g > 0`` the system's ``C`` gets the equivalent viscous damping
    (:func:`flaap.gust.equivalent_viscous`, zeta = g / 2 at each natural frequency) for the time integrations
    (discrete gust, turbulence realisation, loads_output), which cannot hold a complex stiffness."""
    from .. import gust as G
    from .. import gust_shapes as GS
    from ..errors import InputError
    ns = sysm.ns
    rn = v.get("response_nodes")
    if rn not in (None, "", []):
        rd = v.get("response_dofs", ["uz"])
        try:
            grp = GS.node_output_group(case, ns, rn if isinstance(rn, list) else [rn],
                                       rd if isinstance(rd, list) else [rd])
        except ValueError as e:
            raise InputError(str(e), field_name="response_nodes") from None
        sysm.add_output(grp)
        out.log(f"response_nodes: outputs {', '.join(grp.labels[:12])}{' ...' if len(grp.labels) > 12 else ''} "
                "(mode shapes at the node, case axes, m / rad)")
    rx = v.get("reaction_dofs")
    if rx not in (None, "", []):
        try:
            grp = GS.reaction_output_group(case, ns, GS.reaction_pairs(rx))
        except ValueError as e:
            raise InputError(str(e), field_name="reaction_dofs") from None
        sysm.add_output(grp)
        out.log(f"reaction_dofs: outputs {', '.join(grp.labels)} (K u + M u'' at the constrained DOF of the "
                "Nastran FE deck, deck basic axes, N / N m; the applied load at that DOF is not included)")
    C0 = np.array(sysm.C, float, copy=True)
    g = float(v.get("structural_damping_g") or 0.0)
    if g:
        sysm.C = sysm.C + G.equivalent_viscous(sysm.M, sysm.K, g)
        out.summary["structural_damping_g"] = _num(g)
        out.summary["structural_damping_note"] = (
            "continuous gust frequency response: complex stiffness K (1 + i g); time integrations (discrete gust, "
            "turbulence realisation, loads_output): equivalent viscous damping zeta = g / 2 at each natural "
            "frequency (rigid-body modes undamped)")
        out.log(f"structural_damping_g {g:g}: K (1 + i g) in the turbulence frequency response; equivalent viscous "
                f"zeta = {g / 2:g} per mode in the time integrations")
    return C0, g


def _turbulence_stats(out, v, sysm, ss, tab, V, rho, L, outputs, C_visc, g):
    """A_bar, N0 and output PSDs of the continuous gust (:func:`flaap.gust.turbulence_stats`).

    vonkarman / dryden with turbulence_method rfa, no structural_damping_g and no turbulence_frequencies: the
    state-space frequency response on the lines of :func:`flaap.gust.turbulence_lines` up to 2.5 x its highest root
    (:func:`flaap.gust.turbulence_from_ss`).  Otherwise :func:`flaap.gust.turbulence_frf` (rfa with K (1 + i g), or direct on the tabulated
    GAFs with gaf_interp) on the frequency lines: turbulence_frequencies, else the deck's FREQ set (gust_psd
    deck), else 4000 lines over the PSD table, else the default lines; lines where the PSD is zero are not
    evaluated."""
    from .. import gust as G
    from .. import gust_shapes as GS
    from ..errors import InputError
    spec = GS.spectrum(v)
    method = str(v.get("turbulence_method", "auto") or "auto").lower()
    if method == "auto":
        eg = G.gust_fit_error(sysm, tab)
        method = "direct" if eg is not None and eg > RFA_FIT_WARN else "rfa"
        if eg is not None:
            out.summary["rfa_fit_error_gust_between_k"] = _num(eg)
        if method == "direct":
            out.log(f"turbulence_method auto -> direct: between the tabulated k the rational fit of the gust column "
                    f"misses the interpolated table by {100 * eg:.1f} % (> {100 * RFA_FIT_WARN:g} %); the RMS loads are "
                    "solved on the tabulated GAFs")
        else:
            from ..notices import warn
            for msg in getattr(out, "rfa_pending", []):
                out.log(f"  warning: {msg}")
                warn(msg)
    interp = str(v.get("gaf_interp", "cubic")).lower()
    tf = v.get("turbulence_frequencies")
    tb = GS.ACTIVE_PSD if spec == "table" else None
    if spec != "table" and method == "rfa" and not g and tf in (None, "", []):
        return G.turbulence_from_ss(ss, V, outputs, L=L, spectrum=spec)
    out.summary["turbulence_method"] = method
    if tf not in (None, "", []):
        f = np.linspace(float(tf[0]), float(tf[1]), int(tf[2]))
        src = f"turbulence_frequencies {f[0]:g} .. {f[-1]:g} Hz, {f.size} lines"
        omega = 2 * np.pi * f
    elif tb is not None and tb.freqs is not None:
        omega = 2 * np.pi * tb.freqs
        src = f"the deck's FREQ set: {tb.freqs.size} lines {tb.freqs[0]:g} .. {tb.freqs[-1]:g} Hz"
    elif tb is not None:
        f0, f1 = tb.f_range
        omega = np.linspace(max(2 * np.pi * f0, 1e-3), 2 * np.pi * f1, 4000)
        src = f"4000 lines over the PSD table {omega[0] / (2 * np.pi):.4g} .. {f1:g} Hz"
    else:
        omega = G.turbulence_lines(2.5 * np.max(np.abs(ss.eig().imag)), V, L)
        src = f"{omega.size} lines 1e-3 .. {omega[-1]:.4g} rad/s (2.5 x the highest root)"
    Phi = G.psd_function(spec)(omega, V, 1.0, L)
    active = Phi > 0
    zero = active & (omega <= 0)
    if zero.any():
        try:
            rigid = np.linalg.cond(np.asarray(sysm.K, float)) > 1e12
        except np.linalg.LinAlgError:
            rigid = True
        if rigid:
            active &= omega > 0
            out.log("  warning: the 0 Hz line carries gust PSD but the model has rigid-body modes (singular K): its "
                    "static response is unbounded and the line is left out of the integrals")
            out.summary["turbulence_zero_line"] = "left out (rigid-body modes)"
    if method == "direct" and (tab is None or tab.Qg is None):
        raise InputError("turbulence_method direct needs the GAF table with its gust column", field_name="turbulence_method")
    H = G.turbulence_frf(sysm, V, rho, omega, outputs, g=g, method=method, table=tab, interp=interp, C=C_visc,
                         active=active)
    if not np.all(np.isfinite(H)):
        raise InputError("the turbulence frequency response is not finite on some frequency lines (a singular "
                         "system, e.g. 0 Hz with rigid-body modes)", field_name="turbulence_frequencies",
                         hint="turbulence_frequencies 0.01, 10, 400")
    res = G.turbulence_stats(omega, H, V, outputs, L, spec)
    res["lines"] = {"omega": omega, "active": active, "method": method, "g": g, "interp": interp, "C": C_visc}
    out.summary["turbulence_frequency_lines"] = [_num(float(omega[0] / (2 * np.pi))),
                                                  _num(float(omega[-1] / (2 * np.pi))), int(omega.size)]
    how = ("Roger state space" + (", K (1 + i g)" if g else "") if method == "rfa"
           else f"tabulated GAFs, {interp} in k (k = {', '.join(f'{x:g}' for x in tab.k[:8])}"
                f"{' ...' if tab.k.size > 8 else ''}), K (1 + i g = {g:g})")
    out.log(f"turbulence frequency response: {how}; lines: {src}; moments by the trapezoid rule")
    if method == "direct":
        out.summary["gaf_interp"] = interp
        kmax = float(tab.k.max())
        if omega[-1] * tab.bref / V > kmax * (1 + 1e-9):
            out.log(f"  warning: the frequency lines reach k = {omega[-1] * tab.bref / V:.4g}, above the last tabulated "
                    f"k = {kmax:g}: Q(k) is held at its last value there")
    if tb is not None:
        from scipy.integrate import trapezoid
        f = omega / (2 * np.pi)
        frac = float(trapezoid(np.where(active, tb(f), 0.0), f)) / max(tb.variance, 1e-300)
        out.summary["gust_psd_variance_on_lines"] = _num(frac)
        out.log(f"  the frequency lines carry {100 * frac:.2f} % of the gust PSD table's variance (trapezoid)")
    return res


def _gust_fg(out, v, alt):
    """Flight profile alleviation factor F_g at the analysis altitude (14 CFR 25.341(a)(6), audit A3/U5).

    gust_weights (MLW, MTOW, MZFW) + zmo -> sea-level F_g = 0.5 (F_gz + F_gm) (:func:`flaap.gust.cs25_fg`);
    otherwise fg.  With zmo the sea-level value rises linearly to 1.0 at Z_mo (:func:`flaap.gust.fg_at_altitude`);
    without zmo fg is applied as given at this altitude (logged and in results.txt).  Writes F_g,
    F_g_sea_level and F_g_source to the summary; returns F_g."""
    from .. import gust as G
    zmo, w = v.get("zmo"), v.get("gust_weights")
    if w not in (None, "", []):
        mlw, mtow, mzfw = (float(a) for a in w)
        fsl = G.cs25_fg(float(zmo), mlw, mtow, mzfw)
        src = (f"gust_weights MLW/MTOW = {mlw / mtow:.4g}, MZFW/MTOW = {mzfw / mtow:.4g}, Z_mo = {float(zmo):g} m: "
               f"sea-level F_g = 0.5 (F_gz + F_gm) = {fsl:.4g}")
    else:
        fsl = float(v.get("fg", 1.0))
        src = f"fg = {fsl:g}"
    if zmo is not None:
        fg = G.fg_at_altitude(fsl, alt, float(zmo))
        src += f" at sea level, raised linearly to 1.0 at Z_mo = {float(zmo):g} m -> F_g({alt:.0f} m) = {fg:.4g}"
        out.summary["F_g_sea_level"] = _num(fsl)
    else:
        fg = fsl
        if fg != 1.0:
            src += (" applied as given at this altitude (no zmo: not treated as the sea-level value of "
                    "25.341(a)(6))")
    out.summary["F_g"] = _num(fg)
    out.summary["F_g_source"] = src
    out.log(f"gust alleviation F_g = {fg:.4g} ({src})")
    return fg


def _turbulence_response(out, v, case, ss, V, alt, L, res, span, outputs, st=None):
    """Continuous turbulence: CS-25.341(b) design load increments A-bar U_sigma (spanwise envelope +-), and
    one random von Karman realisation (sigma = U_sigma) simulated on the state space for the time-resolved
    spanloads and the deformation animation.  The realisation illustrates the response; the design values
    are the statistical A-bar U_sigma, not the realisation's peaks."""
    from .. import gust as G
    from . import response as R
    from .. import gust_shapes as GS
    us = _u_sigma(out, v, alt)
    lab = list(res["labels"])
    Abar = np.atleast_1d(res["Abar"])
    out.summary["design_increment"] = {l: _num(Abar[i] * us) for i, l in enumerate(lab)
                                       if not (span and l in span["set"])}
    out.summary["A_bar_note"] = ("A_bar = RMS of the output per 1 m/s of gust RMS (output unit per m/s); "
                                 "N0 = mean zero-crossing rate of the output [1/s]")
    out.summary["design_increment_note"] = ("design_increment = A_bar x U_sigma per output (U_sigma in m/s, key "
                                            "U_sigma): the CS-25.341(b) design load increment, a 1-sigma design "
                                            "value, not a time-history peak; forces in N, moments in N m, eta / "
                                            "etadd in modal units")
    # random realisation: sum of cosines with random phases, one-sided von Karman PSD (sigma = U_sigma)
    wst = np.abs(ss.eig().imag)
    wmax = max(float(np.max(wst)) if wst.size else 1.0, 1.0)
    w_hi = min(2.5 * wmax, float(res["omega"][-1]))
    dt = min(2 * np.pi / w_hi / 8, 0.01)
    T = float(v.get("turbulence_duration", 10.0))
    t = np.arange(0.0, T + dt / 2, dt)
    from ..gust_shapes import (realisation as _realisation, realisation_lines as _real_lines,
                               realisation_variance as _real_var, spectrum_name as _spec_name)
    from .signal_units import _TRANSLATION
    # the aircraft is in the turbulence before the record starts: the gust grows from zero over a run-in that is
    # left out of the record (a sudden start is a sharp-edged gust, larger than what the turbulence does)
    n0 = int(np.ceil(min(max(2.0, 0.2 * T), 10.0) / dt))
    tr = np.arange(-n0, t.size) * dt
    nf = _real_lines(T, w_hi)
    wg, wgd = _realisation(v, V, us, L, tr, w_hi, nf)                           # gust_psd spectrum, sum of cosines
    x = np.clip(1.0 + tr / (n0 * dt), 0.0, 1.0)
    wgd = wgd * np.sin(0.5 * np.pi * x) ** 2 + wg * np.sin(np.pi * x) * 0.5 * np.pi / (n0 * dt) * (tr < 0)
    wg = wg * np.sin(0.5 * np.pi * x) ** 2
    var_rep = _real_var(v, V, us, L, w_hi, nf)                                      # PSD integral over [0, w_hi]
    out.summary["turbulence_band_rad_s"] = [0.0, _num(w_hi)]
    out.summary["turbulence_variance_fraction"] = _num(var_rep / max(us * us, 1e-300))
    out.log(f"turbulence realisation: PSD band 0 .. {w_hi:.4g} rad/s ({w_hi / (2 * np.pi):.4g} Hz) = "
            f"{100 * var_rep / max(us * us, 1e-300):.2f} % of sigma^2 (variance above the band is not simulated)")
    u = np.zeros((tr.size, len(ss.inputs)))
    u[:, ss.inputs.index("wg")] = wg
    u[:, ss.inputs.index("wg_dot")] = wgd
    y, _ = ss.simulate(tr, u)
    y, wg, wgd = y[n0:].copy(), wg[n0:], wgd[n0:]
    labels = list(ss.outputs)
    for i, l in enumerate(labels):                       # the drift of a free aircraft counts from the record start
        if l.startswith("eta:") and l[4:] in _TRANSLATION:
            y[:, i] -= y[0, i]
    # display record: at most ~2000 samples (the statistics above are analytic, not from this record)
    sub = slice(None, None, max(1, int(np.ceil(t.size / 2000))))
    ts, ys, ws = t[sub], y[sub], wg[sub]
    series = {"wg [m/s]": ws}
    series.update(_gust_physical(case, G.GustResult(ts, ys, labels, ws, 0.0, us)))
    root = span["labels"][1] if span else None                                  # bending of the root cut
    series.update({l: ys[:, labels.index(l)] for l in outputs if l == root or not (span and l in span["set"])})
    ttl = f"{_spec_name(v)} turbulence realisation, U_sigma = {us:.3g} m/s, L = {L:g} m"
    write_timehist(out, "turbulence", ts, series, ttl,
                   {"V": V, "U_sigma": us, "L": L, "seed": int(v.get("turbulence_seed", 1)),
                    "wg_rms_sample": float(np.sqrt(np.mean(wg ** 2))),
                    "band_hi_rad_s": float(w_hi), "variance_represented": float(var_rep),
                    "run_in_s": float(n0 * dt), "note": "one random realisation; design loads are A_bar * U_sigma (results.txt)"})
    env = None
    if span:
        j = [lab.index(l) for l in span["labels"]]
        d = Abar[j] * us
        env = (d, -d)
        out.summary["spanload_envelope"] = "spanload_turbulence.txt (+- A_bar U_sigma, CS-25.341(b) increment)"
    sname = span["labels"][1] if span else next((l for l in labels if l.endswith(".Mx")), None)
    # spanloads / animation: a window around the largest root bending of the realisation, ~200 samples
    ref = y[:, labels.index(sname)] if sname in labels else wg
    try:                                                 # first elastic natural frequency (not an aero lag root)
        wn = np.sqrt(np.abs(np.linalg.eigvals(np.linalg.solve(case.M, case.K)).real))
        f1 = float(np.min(wn[wn > 2 * np.pi * 0.05])) / (2 * np.pi)
    except (ValueError, np.linalg.LinAlgError):
        f1 = 1.0
    half = 0.5 * min(max(2.0, 6.0 / f1), T)
    kp = int(np.argmax(np.abs(ref)))
    t0 = min(max(t[kp] - half, 0.0), max(T - 2 * half, 0.0))
    win = np.nonzero((t >= t0) & (t <= t0 + 2 * half))[0]
    win = win[::max(1, int(np.ceil(win.size / 200)))]
    sig = (sname if sname in labels else "wg [m/s]", ref[win])
    notes = R.time_response_outputs(out, v, case, t[win], labels, y[win], "turbulence", ttl + " (window at peak)",
                                    span, env=env, signal=sig, env_label="± Ā U_σ (CS-25 design increment)",
                                    meta={"U_sigma": us, "L": L, "envelope": "+- A_bar U_sigma (design increment)",
                                          "window": [float(t[win[0]]), float(t[win[-1]])]},
                                    stations=st, basis="CS-25 design increment +- A_bar U_sigma")
    if span:
        out.summary["root_loads_note"] = ("root_loads = +- A_bar x U_sigma (same design increment as "
                                          "design_increment) of the span cut span01 (y = root_loads.y in m, "
                                          "Fz_min = -Fz_max by construction): "
                                          + notes.get("root_loads_def", "").replace("root_loads = ", "", 1)
                                          + "; the station loads (peak.* / station_loads_note) are the time "
                                            "realisation, not the design increment A_bar U_sigma")


def _gust_spanload(out, v, case, r, env, span, Hc, key, st=None, prof=None):
    """Spanwise loads (envelope over every gradient H, distribution in time for the critical H) and the
    animation of the deformed wing for the critical gust."""
    from . import response as R
    emax = emin = None
    if span:
        lab = env["labels"]
        j = [lab.index(l) for l in span["labels"]]
        emax, emin = env["max"][:, j].max(0), env["min"][:, j].min(0)
        out.summary["spanload_envelope"] = "spanload_gust.txt (max / min over all gradients H)"
    sname = next((l for l in r.labels if l.endswith(".Mx") and not (span and l in span["set"])),
                 span["labels"][1] if span else key)                    # root bending, as in the span panel
    sig = (sname, r.y[:, r.labels.index(sname)]) if sname in r.labels else ("wg [m/s]", r.wg)
    R.time_response_outputs(out, v, case, r.t, r.labels, r.y, "gust",
                            (prof.title(Hc, r.Uds) if prof is not None
                             else f"1-cos gust H = {Hc:.1f} m, U_ds = {r.Uds:.2f} m/s"), span,
                            env=(emax, emin) if span else None, signal=sig,
                            meta={"H": Hc, "Uds": r.Uds, "envelope": "all gradients H"},
                            stations=st, basis="gust load increment (zero without gust), envelope over all gradients H")


def _trim_free(v, case):
    free = v.get("trim_free")
    if free in (None, "", "none", []):
        free = [v.get("control", case.controls[0] if case.controls else "elevator")]
    return [free] if isinstance(free, str) else list(free)


def _demo_parts(v, base, out, free=True, want=None):
    """Free-flying aircraft (demo_aircraft or any model with plunge + pitch body axes), its GAF table
    (with control columns) and the monitor stations.  ``free=False`` also accepts a restrained (clamped)
    structure (maneuver abrupt / command: response of the wing to the control input).  ``want(case)`` lists
    the controls the route will use: they are checked before the (slow) GAF table."""
    from ..loads import MonitorStation
    if v.get("model") == "trim":
        v = dict(v, k_list=[0.0])  # static equilibrium needs no unsteady GAF grid
    case = build_case(v, base, with_controls=True)
    if free and not {"plunge", "pitch"} <= set(case.names):
        from ..errors import InputError
        from .specs import free_flying_refusal
        msg, hint, fld = free_flying_refusal(v, str(v.get("model")), str(v.get("mode")))
        raise InputError(msg, field_name=fld, hint=hint, caused_by="CFG-ROUTE-003")
    if not case.controls:
        raise ValueError("trim/static and maneuver need a control surface (controlN)")
    bad = [c for c in (want(case) if want else []) if c not in case.controls]
    if bad:
        from ..errors import InputError
        raise InputError(f"control {', '.join(map(repr, bad))} is not defined; controls: {', '.join(case.controls)}. "
                         f"Set control to one of them, or move several together with control_linkN name, control, "
                         f"gain, ... (e.g. both ruddervators of a V-tail as pitch)",
                         field_name="trim_free" if v.get("trim_free") not in (None, "", "none", []) else "control")
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case)
    write_cp(out, tab)
    st = _stations(v)
    if not st and v.get("structure") == "demo_aircraft":
        st = [MonitorStation("root", [0, 0.05, 0], [0, 1, 0], ("Fz", "Mx", "My"))]
    return case, tab, st


def route_trim(out, v, base):
    from ..trim import G0, StaticAeroelastic, load_rows_from_table
    if v["mode"] == "divergence":
        case = build_case(dict(v, k_list=[0.0]), base)
        write_modes(out, case)
        write_aero_mesh(out, case)
        tab = gaf_table(out, case)
        write_cp(out, tab, "Steady dCp per mode")
        sa = StaticAeroelastic.from_table(case.M, case.K, tab)
        from .response import rigid_mask
        free = rigid_mask(case)                          # rigid-body motions held, as in trim / control
        if free.all():
            from ..errors import InputError
            raise InputError("The model has only rigid-body modes, so there is no elastic deformation that could "
                             "diverge.", field_name="nmodes")
        el = np.where(~free)[0]
        if free.any():
            out.log(f"  {int(free.sum())} rigid-body motion(s) of the free-flying model are held: the result is the "
                    "divergence of the elastic modes at a fixed attitude")
            out.summary["divergence_note"] = "rigid-body motions held (fixed attitude); elastic modes only"
        qd = sa.divergence([int(i) for i in el])
        rho = density(v)
        out.summary["q_divergence"] = _num(qd) if qd else None
        out.summary["V_divergence"] = _num(math.sqrt(2 * qd / rho)) if qd else None
        out.log(f"divergence dynamic pressure: {qd} Pa" + (f", V_D = {math.sqrt(2 * qd / rho):.2f} m/s at rho {rho}"
                                                          if qd else " (none)"))
        if v.get("plots", True):
            plot_modes(out, case); plot_cp(out, case, tab, 0)
        _divergence_mode_outputs(out, v, case, sa.K, sa.Q0[:, :sa.ns], rho, el)
        return
    if v["mode"] == "control":
        return _trim_control(out, v, base)
    if v["mode"] == "loads":
        return _trim_loads(out, v, base)
    if v["mode"] == "survey":
        from .survey_routes import route_survey
        return route_survey(out, v, base)
    from .trim_routes import general_static, has_jig_keys, trim_derivatives, trim_general
    if v["mode"] == "derivatives":
        return trim_derivatives(out, v, base)
    if general_static(v) or has_jig_keys(v):    # lateral / several controls / limits / jig shape: flaap.trim general
        return trim_general(out, v, base)
    from . import response as R
    case, tab, st = _demo_parts(v, base, out, want=lambda c: _trim_free(v, c))
    ac = case.modal
    span_st = R.auto_span_stations(case, int(v.get("span_stations", 10) or 0)) if case.mesh is not None else []
    mviews, minert, mon = _static_monitors(out, v, case, base, st)          # Nastran MONPNT1
    all_st = list(st) + list(span_st) + list(mviews)
    rows = load_rows_from_table(tab, case.mesh, all_st) if all_st else None
    inert = {}
    fe = getattr(ac, "fe", None) is not None or R.net_mass(case) is not None      # the loads are net
    if st or span_st:
        inert.update(R.station_inertia(out, case, list(st), list(span_st)))
    inert.update(minert)
    sa = StaticAeroelastic.from_table(ac.M, ac.K, tab, load_rows=rows, inertia_rows=inert)
    V, rho, nz = float(v["velocity"]), density(v), float(v.get("nz", 1.0))
    free = _trim_free(v, case)
    # longitudinal 1-g trim: two rigid equations (vertical force = n_z W, pitching moment = 0) for the
    # incidence (pitch) and ONE free control; every other control is held at its 'deflections' angle (default 0)
    bad = [f for f in free if f not in case.controls]
    if bad:
        from ..errors import InputError
        raise InputError(f"trim control {', '.join(bad)} is not defined; controls: {', '.join(case.controls)}",
                         field_name="trim_free")
    if len(free) != 1:
        raise ValueError(f"trim/static solves the incidence and ONE control from the vertical-force and pitching-"
                         f"moment equations; trim_free lists {len(free)} ({', '.join(free)}). Choose one control "
                         f"to trim with and hold the others with deflections name, deg, ...")
    held = {c: d for c, d in deflections(v, case.controls).items() if c not in free}
    tr = sa.solve(0.5 * rho * V * V, fixed={"plunge": 0.0, **{c: math.radians(d) for c, d in held.items()}},
                  free=free, accel={"plunge": nz * G0})
    others = [f"{c} held at {held.get(c, 0.0):g} deg" for c in case.controls if c not in free]
    out.log(f"  trim: incidence + {free[0]} solved" + (f"; {', '.join(others)}" if others else ""))
    span_loads = None
    if span_st:
        labs = [l for s in span_st for l in s.labels]
        span_loads = (labs, np.array([[tr.loads.pop(l) for l in labs]]))   # span cuts go to spanload_trim.txt
    _write_monitors(out, "trim", mon, static=_pop_monitors(tr.loads, mon),
                    note=f"trimmed static loads at n_z = {nz:g}: aero (flexible, trimmed) and inertia of n_z g "
                         "(Nastran SOL 144 AEROSG2D / INERTIAL / TOTAL)", meta={"nz": nz, "velocity": V})
    out.log(tr.summary())
    out.summary.update({"velocity": V, "density": rho, "nz": nz,
                        "alpha_deg": _num(np.degrees(tr["pitch"])),
                        **{f"{f}_deg": _num(np.degrees(tr[f])) for f in free},
                        "trim_control": free[0],
                        "controls_deg": {c: _num(np.degrees(tr[c])) for c in case.controls},
                        "loads": {k: _num(x) for k, x in tr.loads.items()}})
    from .trim_routes import reference_lengths, static_trim_facts
    out.summary.update(static_trim_facts(sa, case, tr, reference_lengths(case.mesh, v, case)[0]))
    (out.dir / "trim.txt").write_text(tr.summary() + "\n", encoding="utf-8")
    out.file("trim.txt", "text", "Trim result")
    if tr.cp is not None:
        cp = np.real(np.asarray(tr.cp)).ravel()
        out.data("cp", {"k": [0.0], "modes": ["trim"], "re": [[jlist(cp, 5)]], "im": [[[0.0] * cp.size]],
                             "mach": case.mach, "bref": case.bref}, "cp", "Trimmed steady dCp")
        if v.get("plots", True):
            plt = _plt()
            from matplotlib.collections import PolyCollection
            fig, ax = plt.subplots(figsize=(7, 4))
            pc = PolyCollection(case.mesh.corners[:, :, :2], array=cp, cmap="viridis", edgecolor="none")
            ax.add_collection(pc); ax.autoscale(); ax.set_aspect("equal"); fig.colorbar(pc, ax=ax, label="dCp")
            ax.set_title(f"Trimmed dCp, n_z = {nz}, V = {V} m/s")
            out.savefig(fig, "trim_cp.png", "Trimmed pressure")
    # trimmed state: generalized coordinates and the static elastic deformation
    out.summary["trim_state"] = {n: _num(x) for n, x in zip(tr.names, tr.xi)}
    title = f"Trimmed aircraft, n_z = {nz}, V = {V} m/s"
    sp = None
    if span_loads is not None:
        res = R.write_spanload(out, "trim", span_st, span_loads[0], [0.0], span_loads[1], title,
                               method="fsm" if fe else "aero", suffix="", plots=False,
                               note="static trimmed loads (aero + 1 g / n_z inertia)" if fe else
                               "static trimmed loads, aerodynamic part only (no FE mass matrix)",
                               meta={"nz": nz, "velocity": V})
        ix = res["idx"]
        out.summary["root_loads"] = {c: _num(span_loads[1][0, ix[c][0]]) for c in R.COMPONENTS}
        out.summary.update(R.trim_load_notes(fe, float(res["y"][0]), bool(out.summary.get("loads"))))
        sp = {"y": res["y"], "comp": "Mx", "Y": span_loads[1][0, ix["Mx"]], "unit": "N m",
              "title": "spanwise bending Mx (trimmed)"}
    from ..io.structural_recovery import write_structural
    write_structural(out, case, "trim", eta=tr.xi)
    if v.get("plots", True) and case.mesh is not None:
        eta = np.asarray(tr.xi, float).copy()
        eta[:len(case.names)][R.rigid_mask(case)] = 0.0                  # elastic deformation + control
        cp = None if tr.cp is None else np.real(np.asarray(tr.cp)).ravel()
        try:
            R.write_deformed_still(out, "trim_deformed", case, eta, title, color=cp, color_label="dCp", span=sp)
        except Exception as e:                                           # noqa: BLE001
            out.log(f"  trim deformation figure failed: {e}")


def _trim_control(out, v, base):
    """Static aeroelastic response of a restrained (clamped) wing to a control deflection: control
    effectiveness (flexible / rigid derivative) versus speed, reversal and divergence speeds, and the deformed
    wing with its pressures and span load at ``velocity`` for ``amplitude_deg``."""
    from ..trim import control_effectiveness, divergence, reversal
    from .vlm_routes import _reference
    from . import response as R
    case = build_case(dict(v, k_list=[0.0]), base, with_controls=True)
    if not case.controls:
        from .specs import method_words
        raise ValueError(f"{method_words('trim', 'control')} needs a control surface, and the case "
                         "has none.")
    ctrl = str(v.get("control") or case.controls[0])
    if ctrl not in case.controls:
        from ..errors import InputError
        raise InputError(f"control {ctrl!r} is not defined; controls: {', '.join(case.controls)}", field_name="control")
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case)
    mesh = case.mesh
    S, c_ref, x_ref = _reference(mesh, v)
    names = list(tab.names)
    ns = len(case.names)
    el = [i for i, r in enumerate(R.rigid_mask(case)) if not r]          # elastic modes (rigid ones held)
    ic = names.index(ctrl)
    Q0 = np.real(tab.Q[0])
    cp0 = np.real(tab.cp[0])                                              # (N, nv) per unit variable
    nz = mesh.normal[:, 2]
    out_kind = str(v.get("effectiveness_output") or ("roll" if mesh.symmetry == "none" else "lift"))
    w = {"lift": nz, "roll": -nz * mesh.force_point[:, 1],
         "pitch": -nz * (mesh.force_point[:, 0] - x_ref)}[out_kind]
    row = (w * mesh.area) @ cp0                                           # output per unit q per variable
    if abs(row[ic]) <= 1e-12 * max(float(np.linalg.norm(row)), 1e-30):
        raise ValueError(f"control {ctrl!r} has zero rigid {out_kind} response, so flexible / rigid effectiveness "
                         "is undefined. Check control panel coverage and gains, or choose a suitable "
                         "effectiveness_output (lift, pitch, roll).")
    K = np.asarray(case.K, float)[np.ix_(el, el)]
    Qee, Qec = Q0[np.ix_(el, el)], Q0[el, ic]
    rho = density(v)
    V = velocity_range(v)
    qs = 0.5 * rho * V ** 2
    qd = divergence(K, Qee)
    stable_static = np.ones(qs.shape, dtype=bool) if qd is None else qs < qd * (1.0 - 1e-8)
    eff = np.full(qs.shape, np.nan)
    if stable_static.any():
        eff[stable_static] = np.atleast_1d(control_effectiveness(K, Qee, Qec, row[el], row[ic], qs[stable_static]))
    qr = reversal(K, Qee, Qec, row[el], row[ic], float(qs.max()))
    unit = {"lift": "lift", "roll": "rolling moment (right wing down +)", "pitch": f"pitching moment about x = {x_ref:.4g} m"}
    out.summary.update({"control": ctrl, "effectiveness_output": out_kind, "density": _num(rho),
                        "q_reversal": _num(qr) if qr else None,
                        "V_reversal": _num(math.sqrt(2 * qr / rho)) if qr else None,
                        "q_divergence": _num(qd) if qd else None,
                        "V_divergence": _num(math.sqrt(2 * qd / rho)) if qd else None})
    if stable_static.any():
        first, last = np.flatnonzero(stable_static)[[0, -1]]
        out.log(f"control effectiveness of {ctrl} on the {unit[out_kind]} (flexible / rigid), rho = {rho:.4g}: "
                f"{eff[first]:.4f} at V = {V[first]:g} -> {eff[last]:.4f} at V = {V[last]:g} m/s")
    else:
        out.log("  no control-effectiveness samples below divergence in the requested sweep")
    no_reversal = (f"none before divergence V_D = {math.sqrt(2 * qd / rho):.2f} m/s"
                   if qd is not None and qd <= qs.max() else f"none up to V = {V.max():g} m/s")
    out.log("  reversal: " + (f"q_R = {qr:.6g} Pa, V_R = {math.sqrt(2 * qr / rho):.2f} m/s" if qr else
                              no_reversal)
            + "; divergence: " + (f"q_D = {qd:.6g} Pa, V_D = {math.sqrt(2 * qd / rho):.2f} m/s" if qd else "none"))
    if qd and qd < qs.max():
        out.log("  warning: the speed sweep passes the divergence speed; beyond V_D the static solution has no "
                "physical meaning (the effectiveness changes sign through infinity there)")
    if v.get("plots", True):
        lim = np.clip(eff, -3.0, 3.0)
        write_curves(out, "control_effectiveness", V, {f"{ctrl} effectiveness ({out_kind})": lim},
                     f"Control effectiveness of {ctrl} ({unit[out_kind]}), rho = {rho:.4g} kg/m^3", "V [m/s]",
                     "flexible / rigid", meta={"V_reversal": out.summary["V_reversal"],
                                               "V_divergence": out.summary["V_divergence"]})
    # static response at 'velocity' to 'amplitude_deg'
    Vr = float(v.get("velocity", V[len(V) // 2]))
    d = math.radians(float(v.get("amplitude_deg", 5.0)))
    q = 0.5 * rho * Vr * Vr
    xi = np.zeros(len(names))
    xi[ic] = d
    if qd is None or q < qd:
        xi[el] = np.linalg.solve(K - q * Qee, q * Qec * d)
    else:
        raise ValueError(f"velocity {Vr:g} m/s is beyond the divergence speed {math.sqrt(2 * qd / rho):.2f} m/s")
    cp = cp0 @ xi
    cp_rigid = cp0[:, ic] * d
    e1 = float(control_effectiveness(K, Qee, Qec, row[el], row[ic], q))
    Fz, Fz_r = cp * mesh.area * nz, cp_rigid * mesh.area * nz
    res = {"velocity": Vr, "q": _num(q), "deflection_deg": _num(math.degrees(d)), "effectiveness": _num(e1),
           "lift_N": _num(q * Fz.sum()), "lift_rigid_N": _num(q * Fz_r.sum()),
           f"{out_kind}_flexible": _num(q * float(row @ xi)), f"{out_kind}_rigid": _num(q * float(row[ic] * d))}
    from . import words_spec as W
    given = v.get("velocity") is not None
    res["velocity_source"] = "given" if given else "middle of the analysed speed range (no velocity was given)"
    out.summary["response"] = res
    out.summary["effectiveness_velocity"] = _num(Vr)
    out.summary["effectiveness_velocity_given"] = bool(given)
    out.summary["effectiveness_velocity_note"] = (
        f"the effectiveness value of the headline ({e1:.5g}) is the flexible / rigid ratio at "
        f"{W.label('velocity')} {Vr:g} m/s, "
        + (f"the speed given in the config" if given else
           f"the middle of the analysed speed range {float(V.min()):g} .. {float(V.max()):g} m/s because no "
           f"{W.label('velocity')} was given; set {W.label('velocity')} to choose the speed")
        + "; the curve of the control effectiveness gives the ratio at every speed")
    out.summary["response_state"] = {n: _num(x) for n, x in zip(names, xi)}
    # rolling-moment effectiveness of every control (same flexible / rigid ratio as above, output = rolling
    # moment right wing down +): only meaningful on a full model (a half model has no roll)
    if mesh.symmetry == "none":
        w_roll = -nz * mesh.force_point[:, 1]
        row_r = (w_roll * mesh.area) @ cp0
        recs = []
        for cn in case.controls:
            if cn not in names:
                continue
            j = names.index(cn)
            rig = float(row_r[j])
            if abs(rig) <= 1e-9 * max(float(np.linalg.norm(row_r)), 1e-30):
                recs.append({"control": cn, "roll_rigid_Nm_per_deg": 0.0, "roll_flexible_Nm_per_deg": 0.0,
                             "roll_effectiveness": None, "V_reversal": None})
                continue
            Qj = Q0[el, j]
            eta = np.linalg.solve(K - q * Qee, q * Qj)
            flex = rig + float(row_r[el] @ eta)
            qrj = reversal(K, Qee, Qj, row_r[el], rig, float(qs.max()))
            recs.append({"control": cn, "roll_rigid_Nm_per_deg": _num(q * rig * math.pi / 180.0),
                         "roll_flexible_Nm_per_deg": _num(q * flex * math.pi / 180.0),
                         "roll_effectiveness": _num(flex / rig),
                         "V_reversal": _num(math.sqrt(2 * qrj / rho)) if qrj else None})
        out.summary["control_roll_effectiveness"] = recs
        out.summary["control_roll_effectiveness_velocity"] = _num(Vr)
    else:
        out.summary["control_roll_effectiveness_note"] = ("not written: the model is a half model "
                                                          "(symmetry symmetric / antisymmetric), which has no roll")
    out.log(f"static response at V = {Vr:g} m/s (q = {q:.5g} Pa), {ctrl} = {math.degrees(d):g} deg: effectiveness "
            f"{e1:.4f}, lift {q * Fz.sum():.5g} N (rigid {q * Fz_r.sum():.5g} N)")
    names_cp = ["flexible", "rigid", ctrl]
    from ..aero.gaf import GAFTable
    cps = np.stack([cp, cp_rigid, cp0[:, ic]], axis=1)[None].astype(complex)
    write_cp(out, GAFTable(np.array([0.0]), np.zeros((1, 3, 3)), None, case.mach, case.bref, names_cp, cps),
             f"Steady dCp: flexible and rigid response to {ctrl} = {math.degrees(d):g} deg at V = {Vr:g} m/s, "
             f"and per rad of {ctrl}")
    strips = [idx for _, idx in mesh.strips()]
    ys = np.array([float(mesh.colloc[idx, 1].mean()) for idx in strips])
    wid = np.array([2 * float(mesh.e[idx[0]]) for idx in strips])
    o = np.argsort(ys)
    if v.get("plots", True):
        write_curves(out, "control_spanload", ys[o],
                     {"flexible": (q * np.array([Fz[i].sum() for i in strips]) / wid)[o],
                      "rigid": (q * np.array([Fz_r[i].sum() for i in strips]) / wid)[o]},
                     f"Span load, {ctrl} = {math.degrees(d):g} deg, V = {Vr:g} m/s", "y [m]", "lift per span [N/m]")
        try:
            R.write_deformed_still(out, "control_deformed", case, xi,
                                   f"{ctrl} = {math.degrees(d):g} deg at V = {Vr:g} m/s: static deformation "
                                   f"(effectiveness {e1:.3f})", color=cp, color_label="dCp")
        except Exception as e:                                           # noqa: BLE001
            out.log(f"  control deformation figure failed: {e}")
        plot_modes(out, case)


def _trim_loads(out, v, base):
    """Static load case of a restrained (clamped) wing: incidence solved for the lift n_z g lift_mass of the
    modelled surfaces (or a fixed alpha), elastic deformation included, other controls held at 'deflections'.
    The box pressures go to the structural nodes by the spline transpose (nodal_loads.txt) and to a ccx
    *CLOAD card (cload_file, default cload.inp) or, structure nastran, Nastran FORCE/MOMENT cards (default
    force.bdf) in the structure's axes and units."""
    from .. import nodal_loads as NL
    from ..aero.gaf import GAFTable, rigid_aero_modes
    from . import response as R
    if v.get("aero_method") == "tsd":
        raise ValueError("trim/loads uses the linear steady aerodynamics (aero_method dlm, sonic, zona7, machbox, piston, ...), "
                         "not tsd")
    case = build_case(dict(v, k_list=[0.0]), base, with_controls=True)
    if "spline_plan" not in case.extra:
        raise ValueError("trim/loads needs a structure splined to the aero mesh (modal-file structure, plate, "
                         "goland, gmsh, ...); demo_aircraft / legacy decks carry no structural node set")
    if R.rigid_mask(case).any():
        raise ValueError("The nodal load case is for a clamped structure, but this model has rigid-body modes; use "
                         "the static trim for a free aircraft.")
    ns = len(case.names)
    ncol = case.modes.h_c.shape[1]
    case.modes = case.modes + rigid_aero_modes(case.mesh, 0.0, ("alpha",))
    z6 = "zona6" in case.extra
    if z6:                            # aero_method zona6: the bodies take the incidence too
        from ..aero.zona6 import BodyModes, pad_body_modes, trim_parameter_body_modes
        z = dict(case.extra["zona6"])
        bm = pad_body_modes(z["body_modes"], ncol)
        tb = trim_parameter_body_modes(z["bodies"], (0.0, 0.0, 0.0), ("alpha",), 1.0, 1.0)
        z["body_modes"] = BodyModes(np.concatenate([bm.d, tb.d], -1), np.concatenate([bm.dx, tb.dx], -1))
        case.extra["zona6"] = z
    from ..trim import JIG, jig_mode
    from .trim_routes import jig_column
    w0 = jig_column(out, case)   # twist / incidence / camber: a column held at 1 (none if antisymmetric)
    if w0 is not None:
        case.modes = case.modes + jig_mode(w0)
        out.log(f"  jig shape (twist / incidence / camber): initial normalwash w0 on {int(np.count_nonzero(w0))} of "
                f"{w0.size} boxes (max |w0| = {float(np.abs(w0).max()):.4g} rad) held at 1 in the load case")
    write_modes(out, case)
    write_aero_mesh(out, case)
    tab = gaf_table(out, case)
    names = list(tab.names)
    ia = names.index("alpha")
    held = {names.index(c): math.radians(d) for c, d in deflections(v, case.controls).items()}
    if w0 is not None:
        held[names.index(JIG)] = 1.0
    rho = density(v)
    V = float(v["velocity"])
    q = 0.5 * rho * V * V
    nz = float(v.get("nz", 1.0))
    tgt = NL.lift_target(nz, v.get("lift_mass"))
    alpha = v.get("alpha")
    if tgt is None and alpha is None:
        raise ValueError("The mass carried by the wing is required for a clamped model unless the angle of attack is "
                         "set (lift = n_z g times that mass).")
    flexible = bool(v.get("flexible", True))
    t0 = time.perf_counter()
    cp0, xl, body = np.real(tab.cp[0]), None, None
    if z6:                            # carry-through boxes -> body pressure (as in the GAFs); body lift counted
        zm = case.extra["zona6_model"]
        bp = zm.bodies
        cp0 = cp0 * ~zm.interior[:, None]
        cpb0 = np.real(zm.body_cp[0])                                 # (Nb, nv) body Cp per variable
        xl = -(cpb0 * (bp.area * bp.normal[:, 2])[:, None]).sum(0)
    r = NL.restrained_load_case(case.K, np.real(tab.Q[0]), cp0, names, case.mesh, q,
                                elastic=range(ns), alpha_index=ia, fixed=held,
                                alpha_deg=None if tgt is not None else float(alpha), lift=tgt, flexible=flexible,
                                extra_lift=xl)
    from ..io.structural_recovery import write_structural
    write_structural(out, case, "loads", eta=r["xi"][:ns])
    # Direct modal reconstruction on the structural grids in the case frame, SI.
    if hasattr(case.modal, "dof_vectors"):
        vec = np.asarray(case.modal.dof_vectors())
        nodes = np.asarray(case.modal.nodes)
        u = (vec[:, :ns] @ np.asarray(r["xi"][:ns])).reshape(len(nodes), -1)
        if u.shape[1] in (3, 6):
            ids = NL.node_ids(case)
            cols = "grid,x_m,y_m,z_m,ux_m,uy_m,uz_m" + (",rx_rad,ry_rad,rz_rad" if u.shape[1]==6 else "")
            np.savetxt(out.dir/"static_displacement.csv", np.c_[ids, nodes, u],
                       header=cols, delimiter=",", comments="", fmt=["%d"]+["%.12g"]*(u.shape[1]+3))
            out.file("static_displacement.csv","data","Modal static displacements in case axes")
            out.summary["maximum_displacement_m"] = float(np.linalg.norm(u[:,:3],axis=1).max())
    F = NL.nodal_forces(case, r["cp"], q)
    chk = NL.load_check(case, r["cp"], q, F)
    if z6:
        from .builder import body_nodal_loads
        Fb = -(q * (cpb0 @ r["xi"]) * bp.area)[:, None] * bp.normal          # (Nb, 3) body panel forces
        _keep(out, "trim_bodies", (bp, cpb0 @ r["xi"], q))
        body = body_nodal_loads(bp, case.modal.nodes, Fb)
        r["body_cp"] = cpb0 @ r["xi"]
        F = F + body["F"]
        body["panel_force"] = Fb.sum(0)
        body["panel_moment"] = np.cross(bp.centroid, Fb).sum(0)
    t_nodal = time.perf_counter() - t0
    qd = r["q_divergence"]
    out.log(f"restrained load case at V = {V:g} m/s (q = {q:.6g} Pa), " +
            (f"lift target n_z g m = {nz:g} x {NL.G0:g} x {float(v['lift_mass']):g} kg = {tgt:.6g} N"
             if tgt is not None else f"alpha = {float(alpha):g} deg") +
            ("" if flexible else " (rigid wing)"))
    out.log(f"  alpha = {r['alpha_deg']:.5f} deg, lift {r['lift']:.6g} N (rigid wing at this alpha "
            f"{r['lift_rigid']:.6g} N); divergence " + (f"q_D = {qd:.6g} Pa" if qd else "none"))
    out.log(f"  nodal loads (spline transpose): sum F = {np.round(chk['force_nodes'], 4).tolist()} N vs box loads "
            f"{np.round(chk['force_aero'], 4).tolist()} N; rel. error force {chk['force_rel_error']:.2e}, "
            f"moment {chk['moment_rel_error']:.2e} ({t_nodal:.2f} s)")
    if max(chk["force_rel_error"], chk["moment_rel_error"]) > NODAL_LOAD_TOL:
        from ..notices import warn
        warn(f"nodal loads do not balance the box loads (rel. error force {chk['force_rel_error']:.2e}, moment "
             f"{chk['moment_rel_error']:.2e} > {NODAL_LOAD_TOL:g}): the spline does not reproduce rigid-body "
             "motion on these nodes (check the spline nodes / spline type)")
    out.summary.update({"velocity": V, "density": _num(rho), "q": _num(q), "nz": nz, "flexible": flexible,
                        "lift_target": _num(tgt) if tgt is not None else None, "alpha_deg": _num(r["alpha_deg"]),
                        "lift": _num(r["lift"]), "lift_rigid": _num(r["lift_rigid"]),
                        "q_divergence": _num(qd) if qd else None,
                        "controls_deg": {c: _num(math.degrees(r["xi"][names.index(c)])) for c in case.controls},
                        "load_state": {n: _num(x) for n, x in zip(names, r["xi"])},
                        "nodal_force_sum": [_num(x) for x in chk["force_nodes"]],
                        "nodal_force_rel_error": _num(chk["force_rel_error"]),
                        "nodal_moment_rel_error": _num(chk["moment_rel_error"])})
    if body is not None:
        nod = body["F"][:, :3].sum(0)
        out.summary["station_loads_body"] = "nodal loads include the body loads (attached / node-fitted bodies)"
        fz_box = float(chk["force_nodes"][2])
        out.summary["nodal_force_sum_with_bodies"] = [_num(float(x)) for x in
                                                      np.asarray(chk["force_nodes"], float)[:3] + nod]
        out.summary["nodal_loads_note"] = (
            f"lift {_num(r['lift'])} N = wing boxes {_num(fz_box)} N (nodal_force_sum, the box loads on the structural "
            f"nodes by the spline transpose, balance to {chk['force_rel_error']:.1e}) + body pressures "
            f"{_num(float(body['panel_force'][2]))} N (body_loads.Fz, added to the nodes afterwards, "
            "nodal_force_sum_with_bodies = both); the lift target counts the exposed wing boxes and the bodies")
        uf = body["unattached_force"]
        out.summary["body_loads"] = {"Fx": _num(body["panel_force"][0]), "Fy": _num(body["panel_force"][1]),
                                     "Fz": _num(body["panel_force"][2]),
                                     "on_nodes": [_num(x) for x in nod], "unattached": [_num(x) for x in uf],
                                     "note": "body pressures of the load case [N, aero axes]; included in the lift and the nodal loads (attached / node-fitted bodies)"}
        out.log(f"  bodies: panel force {np.round(body['panel_force'], 4).tolist()} N, on the structural "
                f"nodes {np.round(nod, 4).tolist()} N (carry-through boxes left out, their load is the body "
                f"pressure)")
        if np.linalg.norm(uf) > 1e-9 * max(float(np.linalg.norm(body["panel_force"])), 1e-30):
            from ..notices import warn
            warn(f"body load {np.round(uf, 4).tolist()} N is on bodies held fixed (no attach grid, fewer "
                 "than 4 structural nodes): it is in the lift but on no structural node")
    if w0 is not None:            # jig-shape lift at alpha 0 and the zero-lift incidence (rigid and as solved)
        kw = dict(elastic=range(ns), alpha_index=ia, fixed=held)
        z0 = NL.restrained_load_case(case.K, np.real(tab.Q[0]), np.real(tab.cp[0]), names, case.mesh, q,
                                     alpha_deg=0.0, flexible=flexible, **kw)
        zr = NL.restrained_load_case(case.K, np.real(tab.Q[0]), np.real(tab.cp[0]), names, case.mesh, q,
                                     lift=0.0, flexible=False, **kw)
        zf = NL.restrained_load_case(case.K, np.real(tab.Q[0]), np.real(tab.cp[0]), names, case.mesh, q,
                                     lift=0.0, flexible=flexible, **kw)
        out.summary["jig"] = {"lift_alpha0": _num(z0["lift"]), "lift_alpha0_rigid": _num(z0["lift_rigid"]),
                              "alpha_zero_lift_deg": _num(zf["alpha_deg"]),
                              "alpha_zero_lift_rigid_deg": _num(zr["alpha_deg"])}
        out.log(f"  jig shape: lift at alpha 0 {z0['lift']:.6g} N (rigid {z0['lift_rigid']:.6g} N); zero-lift alpha "
                f"{zf['alpha_deg']:.5f} deg (rigid {zr['alpha_deg']:.5f} deg)" + ("" if flexible else ", rigid wing"))
    cps = np.stack([r["cp"], np.real(tab.cp[0][:, ia])], axis=1)[None].astype(complex)
    write_cp(out, GAFTable(np.array([0.0]), np.zeros((1, 2, 2)), None, case.mach, case.bref, ["load case", "alpha"],
                           cps), f"Steady dCp of the load case (alpha = {r['alpha_deg']:.4g} deg, V = {V:g} m/s) and "
                                 "per rad of alpha")
    ids = NL.node_ids(case)
    own_ids = getattr(case.modal, "node_ids", None) is None
    id_note = (("The load card uses FLAAP's own node numbers (1, 2, 3, ... in the order of the node table of "
                "modes.txt; its node_id_source says none), not the ids of a solver deck, so it fits a deck only "
                "when that deck is numbered the same way.") if own_ids else
               ("The load card uses the node ids of the source model (the id column of the node table of "
                "modes.txt, node_id_source)."))
    prev = out.summary.get("nodal_loads_note")
    out.summary["nodal_loads_note"] = f"{str(prev).rstrip('.')}. {id_note}" if prev else id_note
    out.data("nodal_loads", {"id": ids.tolist(), "xyz": np.asarray(case.modal.nodes, float).tolist(),
                             "F": F.tolist(),
                             "meta": {"velocity": V, "q": _num(q), "nz": nz, "alpha_deg": _num(r["alpha_deg"]),
                                      "lift": _num(r["lift"]), "frame": "aero axes, SI"},
                             "check": {k: (_num(x) if isinstance(x, float) else [_num(y) for y in x])
                                       for k, x in chk.items()}},
             "nodal_loads", "Aerodynamic loads on the structural nodes (spline transpose)")
    fmt = NL.load_format(case)
    nas = fmt == "nastran"
    name = str(v.get("cload_file") or "cload.inp")
    if nas and name == "cload.inp":                       # the spec default; Nastran cards get their own name
        name = "force.bdf"
    com = [f"FLAAP trim/loads: aerodynamic nodal loads (spline transpose), restrained wing",
           f"V = {V:g} m/s, rho = {rho:.5g} kg/m^3, q = {q:.6g} Pa, Mach {case.mach:g}, n_z = {nz:g}",
           f"alpha = {r['alpha_deg']:.5f} deg, lift {r['lift']:.6g} N (modelled surfaces)",
           "aerodynamic loads only: add the inertia relief in the deck, e.g. " + ("" if nas else "*DLOAD / ")
           + NL.grav_card(case, nz)]
    w = NL.write_case_cload(out.dir / name, case, F, com)
    kind = "Nastran FORCE/MOMENT cards (load set 1)" if nas else "ccx *CLOAD card"
    out.file(name, "text", f"{kind} of the aerodynamic nodal loads")
    out.summary["cload_file"] = name
    out.summary["cload_format"] = fmt
    out.log(f"  {name}: {w['lines']} {'FORCE/MOMENT cards' if nas else '*CLOAD lines'} on {w['nodes']} nodes "
            "(structure axes / solver units)")
    if v.get("loads_output") or v.get("element_stress"):
        from ..loads_net import check_lift_mass, nodal_mass_model
        nm = nodal_mass_model(case)[0]
        if nm is not None:
            check_lift_mass(nm, v)
    if v.get("loads_output"):                         # net nodal loads aero + n_z g inertia (flaap.loads_net)
        from ..loads_net import trim_restrained_net
        trim_restrained_net(out, v, case, F, q, nz, r)
    if v.get("element_stress"):                       # static FE solution aero + n_z g inertia (flaap.stress)
        from ..loads_net import trim_restrained_nodal
        from ..stress import write_element_stress
        from ..stress_history import modal, steady
        if modal(case):                               # K eta = Phi^T (aero + n_z g inertia)
            eta = np.asarray(r["xi"][:ns], float)
            if nm is None:
                from ..notices import warn
                warn("element_stress: without a mass matrix of the grid points (mass_matrix_file) the stresses are those "
                     "of the air loads alone, without the weight and the inertia of the structure")
            else:
                Fnet = trim_restrained_nodal(nm, F, nz)[0]
                eta = np.linalg.solve(np.asarray(case.K, float)[:ns, :ns], nm.Phi[:, :ns].T @ Fnet.ravel())
            steady(out, case, v, eta, "restrained load case")
        else:
            write_element_stress(out, case, nm, None if nm is None else trim_restrained_nodal(nm, F, nz)[0],
                                 "restrained load case", v)
    if v.get("plots", True):
        plt = _plt()
        from matplotlib.collections import PolyCollection
        fig, ax = plt.subplots(figsize=(7, 4))
        pc = PolyCollection(case.mesh.corners[:, :, :2], array=r["cp"], cmap="viridis", edgecolor="none")
        ax.add_collection(pc); ax.autoscale(); ax.set_aspect("equal"); fig.colorbar(pc, ax=ax, label="dCp")
        ax.set_title(f"Load case dCp, n_z = {nz:g}, V = {V:g} m/s, alpha = {r['alpha_deg']:.3g} deg")
        out.savefig(fig, "loads_cp.png", "Load case pressure")
        case.modes = case.modes.select(range(ia))                        # deformed view: elastic + controls
        try:
            R.write_deformed_still(out, "loads_deformed", case, r["xi"][:ia],
                                   f"Load case n_z = {nz:g}, V = {V:g} m/s: static deformation", color=r["cp"],
                                   color_label="dCp")
        except Exception as e:                                           # noqa: BLE001
            out.log(f"  load case deformation figure failed: {e}")



def _divergence_mode_outputs(out, v, case, K, Q0, rho, el=None):
    """Divergence mode shape (K eta = q_D Re Q0 eta) -> summary + figures/divergence_mode.png; ``el``: the modes that
    take part (the others are held)."""
    from ..trim import divergence_mode
    from . import response as R
    try:
        ix = np.arange(K.shape[0]) if el is None else np.asarray(el, int)
        qd, part = divergence_mode(K[np.ix_(ix, ix)], Q0[np.ix_(ix, ix)])
    except np.linalg.LinAlgError:
        return
    if qd is None:
        return
    e = np.zeros(K.shape[0])
    e[ix] = part
    out.summary["divergence_mode"] = {n: _num(x) for n, x in zip(case.names, e)}
    if v.get("plots", True) and case.mesh is not None:
        try:
            R.write_deformed_still(out, "divergence_mode", case, e,
                                   f"Divergence mode, q_D = {qd:.4g} Pa, V_D = {math.sqrt(2 * qd / rho):.1f} m/s")
        except Exception as e2:                                          # noqa: BLE001
            out.log(f"  divergence mode figure failed: {e2}")


def _maneuver_response(out, v, sysm, tab, V, rho, motions, t):
    """Response to the control motions {name: motion(t)}: time integration of the fitted state space, or with
    ``maneuver_method direct`` the Fourier transform on the tabulated GAFs (:class:`flaap.maneuver.DirectManeuver`)."""
    from ..errors import InputError
    from ..maneuver import DirectManeuver, simulate_controls
    if str(v.get("maneuver_method", "rfa")).strip().lower() != "direct":
        return simulate_controls(sysm, V, rho, {c: m(t) for c, m in motions.items()}, t)
    interp = str(v.get("gaf_interp", "cubic")).strip().lower()
    try:
        d = DirectManeuver(sysm, V, rho, tab, list(motions), float(t[-1]), dt=float(t[1] - t[0]), interp=interp)
    except ValueError as e:
        raise InputError(str(e), field_name="maneuver_method", hint="maneuver_method rfa") from None
    out.summary.update({"maneuver_method": "direct", "gaf_interp": interp, "fourier_period_s": _num(d.T),
                        "frequency_lines": int(d.om.size), "frequency_max_hz": _num(d.om[-1] / (2 * np.pi))})
    out.log(f"maneuver_method direct: tabulated GAFs ({interp} in k) and the discrete Fourier transform: {d.om.size} lines "
            f"up to {d.om[-1] / (2 * np.pi):.4g} Hz, period {d.T:.4g} s, time step {d.dt:.3g} s")
    if d.note:
        out.log("  warning: " + d.note)
    kmax = float(tab.k.max())
    if d.k_max_line > kmax * (1 + 1e-9):
        out.log(f"  note: the lines reach k = {d.k_max_line:.4g}; above the last tabulated k = {kmax:g} Q(k) is held")
    return d.run(motions)


def _command_motions(out, v):
    """maneuver / command: ({control: motion(t)}, end time of the last command [s]).  Commands of one control add up,
    then go through the actuator."""
    from ..maneuver import sampled_input
    from .maneuver_spec import command_specs
    from .transient_routes import command_history
    act = v.get("actuator")
    act = None if act in (None, "none") else [float(a) for a in act]
    hist: dict = {}
    for c in command_specs(v):
        tb = c.get("points")
        hist.setdefault(c["control"], []).append(command_history(c))
        if c["key"] != "command_table":
            out.log(f"{c['key']}: {c['control']} {c['shape']} " + (f"{c['amp']:g} deg from t = {c['t0']:g} s"
                    if tb is None else f"({len(tb) // 2} points)") + (f", {c['dur']:g} s" if c["dur"] else ""))
    if act:
        out.log(f"actuator a0/(s^3 + a2 s^2 + a1 s + a0): a0 {act[0]:g}, a1 {act[1]:g}, a2 {act[2]:g}")
    motions = {c: (lambda t, hs=tuple(hs): sampled_input(t, np.radians(sum(h(t) for h in hs)), act))
               for c, hs in hist.items()}
    return motions, max(h.t_last for hs in hist.values() for h in hs)


def route_maneuver(out, v, base):
    from ..maneuver import BODY_MOTIONS, abrupt_input, checked_pitch_maneuver, flight_states, short_period
    ctrls = [v.get("control", "elevator")]
    if v["mode"] == "command":
        motions, t_last = _command_motions(out, v)
        ctrls = list(motions)
    case, tab, st = _demo_parts(v, base, out, free=v["mode"] == "checked", want=lambda c: ctrls)
    free = {"plunge", "pitch"} <= set(case.names)
    flying = free or bool(set(BODY_MOTIONS) & set(case.names))            # some rigid motion, e.g. roll and yaw only
    if flying and not free:
        out.log("free motion of the model: " + ", ".join(n for n in case.names if n in BODY_MOTIONS)
                + " (no plunge / pitch: no short period and no load factor n_z)")
    elif not free:
        out.log("restrained structure (no rigid plunge / pitch): response of the clamped wing to the control "
                "input - elastic deformation and station loads; no flight path, short period or load factor")
    from . import initial_trim as IT
    if IT.wanted(v) and not free:
        from ..errors import InputError
        raise InputError("The structure is clamped, so the response has no trimmed flight before it.",
                         field_name="initial_trim", hint="a free-flying model (rigid_modes true), or leave the key out")
    ini = IT.run(out, v, base, case, float(v["velocity"]), density(v))
    if ini is not None:
        v = dict(v, loads_output=True)
        if v["mode"] == "checked" and abs(ini.nz - 1.0) > 1e-6:
            IT.fail(f"The checked maneuver starts from level flight (n_z = 1); {ini.name} is trimmed at n_z = {ini.nz:g}.", "nz 1 in that file")
    sysm = _system(case, tab, n_ctrl=len(case.controls), out=out)
    if v["mode"] != "checked":
        from ..trim import G0
        sysm.bank_gravity = G0
        if sysm.bank_pair():
            out.log("banked aircraft: the weight component along the wing (g x bank angle) is part of the side motion; "
                    "n_y and the inertia loads use the side acceleration without it, as an accelerometer reads it")
    method = _station_method(case, "both")
    net = None
    if st and v.get("loads_output"):                  # net station loads of loads_method (flaap.loads_net)
        from ..loads_net import _report_source, add_groups, methods_from, nodal_mass_model
        nm, why = nodal_mass_model(case)
        if nm is not None:
            meths, notes = add_groups(sysm, tab, case, st, methods_from(v), nm)
            if v.get("critical_load_sets"):
                from ..loads_net import add_pressure_outputs
                add_pressure_outputs(sysm, tab, case)
            net = {"nm": nm, "why": why, "methods": meths, "notes": notes}
            _report_source(out, nm, why)
            for n in notes:
                out.log("  loads: " + n)
    if v.get("loads_output") and v.get("critical_load_sets") and net is None:
        raise ValueError("Maneuver nodal loads require an FE mass model and a station.")
    if v.get("element_stress") and case.extra.get("mode_stress") is None and not (
            net is not None and v.get("critical_load_sets")):
        from ..loads_net import add_pressure_outputs
        add_pressure_outputs(sysm, tab, case)
    if st and net is None:
        method = _attach_stations(out, case, sysm, tab, st, "both")[0]
    mon = _attach_monitors(out, case, sysm, tab, _monitors(out, v, case, base, st))     # Nastran MONPNT1
    from . import response as R
    span = R.setup_span_stations(out, v, case, sysm, tab)
    spanset = span["set"] if span else set()
    V, rho = float(v["velocity"]), density(v)
    ctrl = ctrls[0]
    if not case.controls:
        from .specs import method_words
        raise ValueError(f"{method_words('maneuver', str(v.get('mode')))} needs a control surface, "
                         "and the case has none.")
    for c in ctrls:
        if c not in case.controls:
            from ..errors import InputError
            raise InputError(f"control {c!r} is not defined; controls: {', '.join(case.controls)}", field_name="control")
    out.summary.update({"velocity": V, "density": rho, "restrained": not flying})
    _ss = sysm.state_space(V, rho, gust=False)
    if free:
        wn, z, _ = short_period(sysm, V, rho)
        out.summary.update({"short_period_wn": _num(wn), "short_period_zeta": _num(z)})
        _short_period_fit_check(out, case, tab, sysm, V, rho, wn, z, int(case.values.get("nlag", 4)))
    runs = None
    if v["mode"] == "checked":
        # 25.331(c)(2): nose-up to nz_limit and, as a separate condition, nose-down to 0 g
        cd = str(v.get("checked_direction", "both")).strip().lower()
        dirs = ("nose_up", "nose_down") if cd == "both" else (cd,)
        lim = v.get("control_limits")
        lim = [] if lim in (None, "none") else (list(lim) if isinstance(lim, (list, tuple)) else [lim])
        trip = [lim[i:i + 3] for i in range(0, len(lim) - 2, 3) if str(lim[i]) == ctrl]
        dlim = np.radians([float(trip[0][1]), float(trip[0][2])]) if trip else None
        va = v.get("v_a")
        out.log("checked maneuver 25.331(c)(2): (iv) is not modelled - the effect of systems on the pitch control "
                "motion (e.g. a stick pusher or flight control laws) is not included; the input is the open-loop "
                "control history of (i) - (iii)")
        runs = []
        for dr in dirs:
            r = checked_pitch_maneuver(sysm, V, rho, ctrl, nz_limit=float(v.get("nz_limit", 2.5)),
                                       V_A=None if va in (None, "none") else float(va),
                                       dt=float(v["dt"]) if v.get("dt") else None, direction=dr, delta_limits=dlim)
            i = r.info
            out.log(f"checked {dr}: omega {i['omega']:.4f} rad/s ({i['omega_source']}; frequency bound pi V/(2 V_A) "
                    f"{i['frequency_bound']}), case {i['case']}: {i['rule']}")
            out.log(f"  amplitude {np.degrees(i['amplitude']):.4f} deg, hold {i['hold']:.4f} s, t_max "
                    f"{i['t_max']:.4f} s, loads counted to t = {i['t_cut']:.4f} s ({i['cut_reason']}), governing "
                    f"n_z {i['nz_peak']:.4f} at t = {i['t_peak']:.4f} s")
            runs.append(("maneuver" if dr == "nose_up" or len(dirs) == 1 else "maneuver_nose_down", dr, r))
    elif v["mode"] == "command":
        dt = float(v.get("dt", 0.005))
        t = np.arange(0.0, float(v.get("t_end", max(4.0, t_last + 3.0))) + dt / 2, dt)
        r = _maneuver_response(out, v, sysm, tab, V, rho, motions, t)
    else:
        t = np.arange(0, float(v.get("t_end", 4.0)), float(v.get("dt", 0.005)))
        # free aircraft: amplitude_deg is a nose-up command = trailing edge up = negative deflection;
        # restrained wing: the deflection itself (positive trailing edge down)
        amp = np.radians(float(v.get("amplitude_deg", 1.0)))
        r = _maneuver_response(out, v, sysm, tab, V, rho, {ctrl: lambda x: abrupt_input(x, -amp if free else amp)}, t)
    if runs is None:
        runs = [("maneuver", None, r)]
    R.decay_summary(out, _ss.A, _ss.states, where="the maneuver response",
                    t_window=max(float(r_.t[-1]) for _, _, r_ in runs))        # longest record of the run(s)
    for name, dr, r in runs:
        S = out.summary if name == "maneuver" else out.summary.setdefault(dr, {})
        series = {f"{c} [deg]": np.degrees(d) for c, d in r.deltas.items()}
        if free:
            series["n_z"] = r.nz
        fs = flight_states(r, V, sysm)
        series.update(R.state_series(fs))
        suf = {"both": (".fsm", ".aero"), "fsm": "", "aero": ".aero"}[method]     # .aero: only next to a deck's net loads
        if net is not None:
            want = {f"{sl}.{m}" for s_ in st for sl in s_.labels for m in net["methods"]}
            load_labels = [l for l in r.labels if l in want and l not in spanset]
        else:
            load_labels = [l for l in r.labels if st and l.endswith(suf) and "." in l
                           and not l.startswith(("eta", "lag")) and l not in spanset
                           and not (mon and l in mon["labels"])]
        for l in r.labels:
            if l in load_labels or (mon and l in mon["labels"]):
                series[l] = r.series(l)
        # elastic generalized coordinates (the rigid plunge / pitch motion is in alpha, q, theta) so the
        # deformation can be replayed in 3-D
        rig = dict(zip(case.names, R.rigid_mask(case)))
        for n in case.names:
            if not rig[n] and f"eta:{n}" in r.labels:
                series[f"eta:{n}"] = r.series(f"eta:{n}")
        series.update({f"eta:{c}": d for c, d in r.deltas.items()})     # control rotation [rad] for the 3-D view
        lateral = [k for k in ("phi", "psi", "beta", "n_y") if k in fs]
        what = ", ".join(r.deltas)
        title = (f"{v['mode']} {what} input on the restrained wing, V = {V} m/s" if not flying else
                 f"{v['mode']} pitch maneuver, V = {V} m/s" if free and len(ctrls) == 1 and not lateral else
                 f"{v['mode']} maneuver ({what}), V = {V} m/s")
        meta = {"scale": r.scale, "control": ctrl if len(ctrls) == 1 else list(ctrls), "restrained": not flying}
        if dr:
            title = f"checked {dr.replace('_', '-')} pitch maneuver, V = {V} m/s"
            meta.update({k: r.info[k] for k in ("direction", "case", "omega", "t_max", "t_cut", "t_peak", "nz_peak", "nz_peak_kind",
                                                  "nz_peak_note")})
        write_timehist(out, name, r.t, series, title, meta)
        _write_monitors(out, name, mon, t=r.t, get=r.series,
                        note=f"peaks of the {title} time history (timehist_{name}.txt); incremental from the trimmed "
                             "initial state, as the station loads")
        if v.get("loads_output") and st and net is not None:    # peaks + correlated loads of every method
            from ..loads_net import net_peaks
            vs_root = ""
            if span:
                vs_root = R.station_vs_root_sentence(float(span["stations"][0].point[1]),
                                                     R.main_surface_names(case), st,
                                                     root_net=span["method"] == "fsm")
            net_peaks(out, v, name, r.t, r.labels, r.series, st, net["methods"], case, net["nm"], net["why"],
                      net["notes"], note=vs_root, response=r, initial=ini, nz=r.nz - 1.0)
        elif v.get("loads_output") and st:            # peaks + correlated loads (flaap.loads_net)
            from ..loads_net import peak_correlated
            peak_correlated(out, v, name, r.t, r.labels, r.series, st, suf if isinstance(suf, str) else suf[0], case)
        if len(load_labels) > 1:
            sig = (load_labels[1], r.series(load_labels[1]))
        elif free:
            sig = ("n_z", r.nz)
        else:
            sig = (f"{ctrl} [deg]", np.degrees(r.delta))
        R.add_loads_basis(out.summary, "maneuver_free" if free else "maneuver_lateral" if flying else "maneuver_restrained")
        prev_root = out.summary.get("root_loads")
        R.time_response_outputs(out, v, case, r.t, r.labels, r.y, name, title, span, signal=sig,
                                controls=dict(r.deltas), stations=st,
                                basis="incremental from the initial (1 g trimmed) state" if flying else
                                "incremental from the undeflected restrained wing",
                                meta={"loads": "incremental from the initial (1 g trimmed) state" if flying else
                                      "incremental from the undeflected restrained wing", "control": meta["control"]})
        if S is not out.summary:                       # nose-down case: its root loads go under nose_down
            rl = out.summary.pop("root_loads", None)
            if prev_root is not None:
                out.summary["root_loads"] = prev_root
            if rl is not None:
                S["root_loads"] = rl
        S["peak_control_deg"] = _num(R.signed_peak(np.degrees(r.delta)))
        if len(ctrls) > 1:
            S["peak_controls_deg"] = {c: _num(np.degrees(d[np.argmax(np.abs(d))])) for c, d in r.deltas.items()}
        if free:
            S["peak_nz"], S["min_nz"] = _num(r.nz.max()), _num(r.nz.min())
        if "alpha" in fs:
            S["peak_alpha_deg"] = _num(R.signed_peak(np.degrees(fs["alpha"])))
            S["peak_q_deg_s"] = _num(R.signed_peak(np.degrees(fs["q"])))
            S["final"] = {"n_z": _num(r.nz[-1]), "alpha_deg": _num(np.degrees(fs["alpha"][-1])),
                          "q_deg_s": _num(np.degrees(fs["q"][-1]))}
        R.lateral_peaks(S, fs)
        if load_labels:
            S["peak_loads"] = {l: _num(np.abs(r.series(l)).max()) for l in load_labels}
        if dr:
            ck = {}
            for k, x in r.info.items():
                if x is None:
                    continue
                if k in ("amplitude", "delta1", "reverse_limit"):
                    k, x = k + "_deg", float(np.degrees(x))
                ck[k] = _num(x) if isinstance(x, float) else x
            S["checked"] = ck
        if free:
            out.log(f"short period wn = {wn:.3f} rad/s, zeta = {z:.3f}; " + (f"{dr}: " if dr else "")
                    + f"peak n_z = {r.nz.max():.3f}" + (f", min n_z = {r.nz.min():.3f}" if dr else ""))
        elif out.summary.get("root_loads"):
            rl = out.summary["root_loads"]
            out.log(f"root loads (incremental): Mx {rl.get('Mx_min')} .. {rl.get('Mx_max')} N m, "
                    f"My {rl.get('My_min')} .. {rl.get('My_max')} N m")
    if v.get("element_stress"):                                             # flaap.stress_history
        from .. import stress_history as SH
        out.stage("Element stresses")
        nm = SH.nodal_model(case)
        SH.write(out, case, nm, v, f"maneuver, V = {V:g} m/s", [
            SH.record(case, nm, dr.replace("_", " ") if dr else name, r_.t, r_.y, r_.labels) for name, dr, r_ in runs],
            initial=ini, basis="to the initial 1 g flight" if flying else "to the undeflected restrained wing")
    if v.get("plots", True) and case.mesh is not None:
        plot_geometry(out, case)


def route_tsd(out, v, base):
    from ..aero.tsd import TSDSolver
    if v["mode"] == "flutter":
        return route_flutter(out, dict(v, mode="pk", aero_method="tsd"), base)
    if v["mode"] == "gaf":
        return route_flutter(out, dict(v, mode="gaf", aero_method="tsd"), base)
    static = v.get("tsd_static_q") is not None                   # else the mean flow needs no spline / modes
    case = build_case(v, base, need_aero=True, need_modes=static, log=out.log)
    surf = _tsd_surface(case)
    write_aero_mesh(out, case)
    out.stage("Transonic mean flow")
    if v.get("tsd_mean_file"):
        return _tsd_steady_lifting(out, v, case, None, {})
    fld = _tsd_sections(out, v, base)                           # tsd_sections / section files (None: names only)
    th = None if fld is not None else tsd_thickness(v.get("tsd_thickness", "naca65a004"))
    grid = tsd_grid_options(v)
    if tsd_lifting(v, base) or "alphas" in v or "tsd_pitch_k" in v or static or getattr(surf, "has_jig", False):
        return _tsd_steady_lifting(out, v, case, th, grid, fld)
    t0 = time.perf_counter()
    sol = TSDSolver(surf, case.mach, th, verbose=v.get("verbose", True) and _run_log, sections=fld,
                    viscous=tsd_viscous_options(v), **grid)
    st = sol.steady(**tsd_steady_options(v))
    out.log(f"TSD steady: {st.iterations} iterations, converged {st.converged}, "
            f"{st.n_supersonic} supersonic points, Cp* = {st.cp_star:.4f} ({time.perf_counter() - t0:.1f} s)")
    xc = sol.wing_xi
    _write_tsd_mean(out, st, case.mach, sol)
    sol.require_converged_mean_flow()
    out.summary.update({"converged": bool(st.converged), "iterations": int(st.iterations),
                        "n_supersonic": int(st.n_supersonic), "cp_min": _num(np.nanmin(st.cp)), "cp_star": _num(st.cp_star)})
    # thickness only (zero incidence, symmetric section): the lower surface carries the same Cp as the upper one,
    # so the section lift int (Cp_lower - Cp_upper) d(x/c) is integrated over the span; it is zero by symmetry
    dcp = np.asarray(st.cp, float) - np.asarray(st.cp, float)
    cl_sec = np.sum(0.5 * (dcp[:, 1:] + dcp[:, :-1]) * np.diff(xc, axis=1), axis=1)
    wsec = np.maximum(np.gradient(np.asarray(st.y[:, 0] if np.ndim(st.y) > 1 else st.y, float)), 0.0)         * np.ptp(np.asarray(st.x, float), axis=1)
    CL_th = float(np.sum(wsec * cl_sec) / np.sum(wsec)) if np.sum(wsec) > 0 else 0.0
    out.summary.update({"alpha_deg": 0.0, "CL": _num(CL_th),
                        "CL_note": "thickness only (zero incidence, symmetric section): upper and lower surface "
                                   "Cp are equal, so the integrated lift coefficient is zero by symmetry"})
    if v.get("plots", True):
        plt = _plt()
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        for j in range(0, st.cp.shape[0], max(1, st.cp.shape[0] // 5)):
            ax[0].plot(xc[j], st.cp[j], label=f"y = {st.y[j]:.3f}")
        ax[0].axhline(st.cp_star, color="k", ls="--", lw=0.8, label="Cp*")
        ax[0].invert_yaxis(); ax[0].set_xlabel("x/c"); ax[0].set_ylabel("Cp (upper)"); ax[0].legend(fontsize=7)
        ax[0].grid(alpha=0.3)
        Y = np.repeat(st.y[:, None], st.x.shape[1], 1)
        cs = ax[1].contourf(st.x, Y, st.cp, 30, cmap="RdBu")
        fig.colorbar(cs, ax=ax[1], label="Cp"); ax[1].set_aspect("equal"); ax[1].set_title("Upper-surface Cp")
        fig.suptitle(f"TSD steady flow, M = {case.mach}")
        out.savefig(fig, "tsd_steady.png", "TSD steady Cp")
        if len(st.residuals):
            write_curves(out, "tsd_residual", np.arange(1, len(st.residuals) + 1), {"residual": st.residuals},
                         "Newton residual", "iteration", "residual", logy=True)


def _write_tsd_mean(out, st, mach, solver):
    if getattr(solver, "background", None) is not None:      # the flow of a file: no thickness, no iteration to report
        out.summary.update(tsd_coefficients=solver.coefficients, tsd_flux_scheme=solver.flux_scheme)
        out.data("tsd_steady", _tsd_steady_data(st, mach), "tsd_steady", f"Steady flow of {solver.background['file']}")
        return
    rhs_t = solver._thickness_rhs()
    source = float(rhs_t.sum())
    rel_src = abs(source) / max(float(np.abs(rhs_t).sum()), 1e-300)      # net source / sum of |source|
    if abs(source) > 1e-6:
        if solver.conservative_thickness:
            out.log(f"  TSD: integrated thickness source {source:.6g} is nonzero. Check the leading and "
                    "trailing edge gaps. A blunt trailing edge is not a closed section.")
        else:
            # a closed section sampled at the nodes leaves a net source of the order of the sampling error at the
            # round leading edge (it falls like sqrt(cell width): TM-4227, 48 x 16 -> 96 x 24: 14 % -> 10 %)
            out.log(f"  TSD: the sampled thickness slopes have a net source of {100 * rel_src:.1f} % of the sum of "
                    f"their absolute values ({source:.3g}). For a closed section this is the sampling error at the "
                    "round leading edge and falls with grid refinement; a section that is open at the trailing edge "
                    "shows it too (check section closure; tsd_conservative_thickness true with tsd_flux_scheme eo "
                    "integrates it over the cell faces).")
    out.summary.update(tsd_edge_quadrature=solver.edge_quadrature, tsd_coefficients=solver.coefficients, tsd_flux_scheme=solver.flux_scheme,
                       tsd_conservative_thickness=solver.conservative_thickness,
                       tsd_thickness_source_integral=source, tsd_thickness_source_relative=rel_src)
    data = _tsd_steady_data(st, mach) if hasattr(st, "cp_lower") else {
        "x": jlist(st.x), "y": jlist(st.y), "cp": jlist(st.cp), "cp_star": _num(st.cp_star),
        "mach": mach, "converged": bool(st.converged), "residuals": jlist(st.residuals), **_tsd_layer_data(st, solver)}
    if hasattr(st, "cp_lower"):
        data.update(_tsd_layer_data(st, solver))
    _tsd_layer_summary(out, st, solver)
    out.data("tsd_steady", data, "tsd_steady", "TSD mean flow used for linearisation")
    held = int(getattr(st, "switches_held", 0) or 0)
    out.summary.update({"tsd_mean_converged": bool(st.converged), "tsd_mean_iterations": int(st.iterations),
                        "tsd_mean_residual": _num(st.residuals[-1]) if st.residuals else 0.0,
                        "tsd_sonic_switches_held": held})
    if held:
        out.log(f"TSD mean flow: sonic switch cycle at the shock, {held} point(s) held at the switch the flow "
                "converged under (the unsteady linearisation uses the same switches)")


def _tsd_layer_data(st, solver):
    """Boundary layer on the wing nodes for ``tsd_steady.txt`` (thicknesses in metres); {} for inviscid flow."""
    bl = getattr(st, "viscous", None)
    if bl is None:
        return {}
    n, L = bl.nchord, float(solver.Lref)
    out = {}
    for s, tail in list(enumerate(("", "_lower")))[:bl.dstar.shape[0]]:
        out.update({f"dstar{tail}": jlist(L * bl.dstar[s, :, :n]), f"theta{tail}": jlist(L * bl.theta[s, :, :n]),
                    f"hbar{tail}": jlist(bl.hbar[s, :, :n]), f"cf{tail}": jlist(bl.cf[s, :, :n])})
    return {"boundary_layer": out}


def _tsd_layer_summary(out, st, solver):
    """Log and results.txt entries of the boundary layer."""
    bl = getattr(st, "viscous", None)
    if bl is None:
        return
    o = solver.viscous
    length = float(o.length or solver.Lref)
    sep = bl.separation()
    names = ("upper", "lower") if bl.cf.shape[0] == 2 else ("upper and lower",)
    out.summary.update({"tsd_reynolds": float(o.reynolds), "tsd_reynolds_length": length,
                        "tsd_transition": float(o.transition), "tsd_layer_iterations": int(bl.iterations),
                        "tsd_hbar_max": _num(np.max(bl.hbar[:, :, :bl.nchord]))})
    out.log(f"TSD boundary layer: Re {o.reynolds:.4g} on {length:.4g} m, turbulent from x/c {o.transition:g}, "
            f"{bl.iterations} coupled iterations, converged {bl.converged}")
    share = []
    for s, name in enumerate(names):
        on = np.isfinite(sep[s, :, 0])
        share.append(100.0 * float(on.mean()))
        if on.any():
            out.log(f"  WARNING: separated flow (negative skin friction) on the {name} surface at {int(on.sum())} of "
                    f"{on.size} span stations, x/c {np.nanmin(sep[s, :, 0]):.3f} to {np.nanmax(sep[s, :, 1]):.3f}. "
                    "The boundary-layer relations are extrapolated there")
    if bl.converged:
        out.summary["tsd_separated_span_percent"] = _num(max(share))


def _tsd_steady_data(st, mach):
    return {"x": jlist(st.x), "y": jlist(st.y), "cp": jlist(st.cp), "cp_lower": jlist(st.cp_lower),
            "cp_star": _num(st.cp_star), "mach": mach, "converged": bool(st.converged),
            "residuals": jlist(st.residuals), "alpha_deg": _num(st.alpha_deg), "CL": _num(st.CL),
            "cl": jlist(st.cl), "shock_upper": jlist(st.shock_upper), "jump_upper": jlist(st.jump_upper),
            "shock_lower": jlist(st.shock_lower), "jump_lower": jlist(st.jump_lower)}


def _tsd_sections(out, v, base_dir):
    """The TSD sections of the config (``builder.tsd_section_field``; None while only analytic names are given).
    Logs each station and writes ``tsd_sections`` (echo), ``tsd_section_eta`` / ``_tc_max`` / ``_camber_max`` /
    ``_removed_incidence_deg`` (one entry per station) to the results."""
    from .builder import tsd_section_field
    fld = tsd_section_field(v, base_dir)
    if fld is None:
        return None
    rows = fld.rows()
    for r in rows:
        out.log(f"TSD section at span fraction {r['eta']:g}: {r['section']}, max t/c {r['tc_max']:.4f}, "
                f"max camber {r['camber_max']:.4f}")
        if abs(r["removed_incidence_deg"]) > 0.01:      # below 0.01 deg: sampling noise of a closed section
            out.log(f"section file {r['section']}: chord line inclined by {r['removed_incidence_deg']:.3f} deg, "
                    "removed; enter it as twist / incidence")
    out.summary.update({
        "tsd_sections": " ".join(f"{r['eta']:g} {r['section']}" for r in rows),
        "tsd_section_eta": jlist([r["eta"] for r in rows]),
        "tsd_section_tc_max": jlist([r["tc_max"] for r in rows]),
        "tsd_section_camber_max": jlist([r["camber_max"] for r in rows]),
        "tsd_section_removed_incidence_deg": jlist([r["removed_incidence_deg"] for r in rows])})
    return fld


def _tsd_steady_lifting(out, v, case, th, grid, fld=None):
    """Lifting TSD mean flow (incidence / camber), optionally an incidence sweep ``alphas``."""
    from ..aero.tsd_lifting import LiftingTSDSolver
    alphas = list(np.linspace(*map(float, v["alphas"][:2]), int(v["alphas"][2]))) if "alphas" in v \
        else [tsd_alpha(v)]
    camber = None if fld is not None else tsd_camber(v.get("tsd_camber"))
    cfd = str(v.get("tsd_mean_file") or "")
    if cfd:                                          # the flow of the file, incidence included
        sol, alphas = _tsd_file_solver(out, v, case.extra.get("config_dir"), _tsd_surface(case), case.mach), [math.nan]
        cfd = f"steady flow of {sol.background['file']}"
    else:
        sol = LiftingTSDSolver(_tsd_surface(case), case.mach, th, alpha_deg=alphas[0], camber=camber,
                               verbose=v.get("verbose", True) and _run_log, sections=fld,
                               viscous=tsd_viscous_options(v), **grid)
    if sol.jig_slope is not None:
        out.log("TSD lifting mean flow on the jig shape: local incidence alpha + incidence + twist(y), "
                "mean line of the surface (see the geometry table)")
    res, shapes = [], []
    funcs = _tsd_modal_funcs(out, case)[0] if v.get("tsd_static_q") is not None else None
    if funcs is not None:
        write_modes(out, case)
    for i, a in enumerate(alphas):
        if not cfd:
            sol.set_alpha(a)
        t0 = time.perf_counter()
        if funcs is None:
            st = sol.steady(warm_start=i > 0, **tsd_steady_options(v))
        else:
            shapes.append(_tsd_static_mean(out, case, sol, funcs, v, shapes[-1].eta if shapes else None))
            st = sol.mean_flow
        _write_tsd_mean(out, st, case.mach, sol)
        sol.require_converged_mean_flow()            # do not continue a sweep from a failed state
        res.append(st)
        out.log(f"TSD lifting steady {cfd or f'alpha = {a:g} deg'}: CL = {st.CL:.4f}, "
                + ("" if cfd else f"{st.iterations} iterations, converged {st.converged}, ") + f"supersonic points upper/lower {st.n_supersonic}/{st.n_supersonic_lower}, "
                f"root shock x/c upper {st.shock_upper[0]:.3f} lower {st.shock_lower[0]:.3f} "
                f"({time.perf_counter() - t0:.1f} s)")
        if len(alphas) > 1:
            out.data(f"tsd_steady_a{i + 1:02d}", {**_tsd_steady_data(st, case.mach), **_tsd_layer_data(st, sol)}, "tsd_steady",
                     f"TSD steady Cp, alpha = {a:g} deg")
    st = res[-1]
    out.data("tsd_steady", {**_tsd_steady_data(st, case.mach), **_tsd_layer_data(st, sol)}, "tsd_steady", f"TSD steady Cp, {cfd or f'alpha = {st.alpha_deg:g} deg'}")
    out.log(st.table())
    if "tsd_pitch_k" in v:
        from ..aero.tsd_periodic import linear_pitch, periodic_pitch
        order = v.get("tsd_pitch_order", 2)
        k, amp, axis = v["tsd_pitch_k"], v["tsd_pitch_deg"], v["tsd_pitch_axis_x"]
        bref = .5*sol.surface.root_chord
        out.stage("Periodic TSD pitch")
        if order == 0:
            result = linear_pitch(sol, k, bref, axis, amp)
            out.log(f"TSD forced pitch, small amplitude (time-linearised): k = {k:g}, linear residual {result.history[-1]:.3g}")
        else:
            result = periodic_pitch(sol, k, bref, axis, amp, order=order,
                                    reuse_lu=v.get("tsd_pitch_reuse_lu", False),
                                    callback=lambda i, e: out.log(f"TSD harmonic balance iteration {i}, residual {e:.4g}"))
        np.savez_compressed(out.dir / "tsd_periodic.npz", k=k, bref=bref, amplitude_deg=amp,
                            axis_x=axis, harmonic=np.arange(len(result.upper)), phases=result.phases,
                            x=sol.wing_x, y=sol.wing_y, xi=sol.wing_xi, eta=sol.wing_eta,
                            mach=sol.mach, gamma=sol.gamma, alpha_deg=sol.alpha_deg,
                            cp_upper=result.upper, cp_lower=result.lower, residuals=result.history,
                            coefficients=sol.coefficients, pml=sol.pml,
                            convention="exp(+i omega t), peak Cp")
        out.file("tsd_periodic.npz", "data", "Pitch Cp, index 0 is the mean, then complex peak harmonics")
        out.summary.update(tsd_pitch_order=order, tsd_pitch_coefficients=sol.coefficients, tsd_pitch_residual=result.history[-1],
                           tsd_pitch_iterations=len(result.history)-1, tsd_pitch_k=k,
                           tsd_pitch_deg=amp, tsd_pitch_axis_x=axis)
        _tsd_pitch_curves(out, sol, result, k, amp)
    A = np.array(alphas)
    CL = np.array([r.CL for r in res])
    if shapes:
        _tsd_static_curves(out, shapes, [f"alpha {a:g} deg" for a in alphas])
        if len(shapes) > 1:
            out.summary.update({f"tsd_static_{k}": jlist([f(s) for s in shapes]) for k, f in (
                ("tip_deflection", lambda s: s.deflection[-1]), ("tip_twist_deg", lambda s: s.twist_deg[-1]),
                ("CL_undeformed", lambda s: s.CL_undeformed))})
    jm = st.cl.size // 2
    sw = {"CL": CL,
          "xs_upper_root": [r.shock_upper[0] for r in res], "xs_lower_root": [r.shock_lower[0] for r in res],
          f"xs_upper_y{jm + 1}": [r.shock_upper[jm] for r in res],
          f"xs_lower_y{jm + 1}": [r.shock_lower[jm] for r in res]}
    out.summary.update({**({} if cfd else {"converged": all(r.converged for r in res), "alpha_deg": jlist(A)}),
                        "CL": jlist(CL),
                        "n_supersonic": int(st.n_supersonic), "n_supersonic_lower": int(st.n_supersonic_lower),
                        "cp_min": _num(np.nanmin(st.cp)), "cp_star": _num(st.cp_star),
                        "shock_upper_root": jlist(sw["xs_upper_root"]),
                        "shock_lower_root": jlist(sw["xs_lower_root"]),
                        **({} if cfd else {
                            "camber": str(v.get("tsd_camber", "flat")).lower() if fld is None else "sections",
                            "thickness": str(v.get("tsd_thickness", "naca65a004")).lower() if fld is None else "sections"})})
    if len(alphas) > 1:
        out.data("curves_tsd_alpha_sweep", {"x": jlist(A, 6), "curves": {k: jlist(c, 6) for k, c in sw.items()},
                                            "xlabel": "alpha [deg]", "ylabel": "CL, shock x/c", "logy": False,
                                            "meta": {"mach": case.mach, "y_mid": _num(st.y[jm])}},
                 "curves", "TSD incidence sweep: CL and shock positions")
    if not v.get("plots", True):
        return
    plt = _plt()
    xi = st.xi
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for j in range(0, st.cp.shape[0], max(1, st.cp.shape[0] // 4)):
        l, = ax[0].plot(xi[j], st.cp[j], label=f"y = {st.y[j]:.3f}")
        ax[0].plot(xi[j], st.cp_lower[j], ls="--", color=l.get_color())
    ax[0].axhline(st.cp_star, color="k", ls=":", lw=0.8, label="Cp*")
    ax[0].invert_yaxis(); ax[0].set_xlabel("x/c"); ax[0].set_ylabel("Cp (solid upper, dashed lower)")
    ax[0].legend(fontsize=7); ax[0].grid(alpha=0.3)
    Y = np.repeat(st.y[:, None], st.x.shape[1], 1)
    for a_, cp, ttl in ((ax[1], st.cp, "Upper-surface Cp"), (ax[2], st.cp_lower, "Lower-surface Cp")):
        cs = a_.contourf(st.x, Y, cp, 30, cmap="RdBu")
        fig.colorbar(cs, ax=a_, label="Cp"); a_.set_aspect("equal"); a_.set_title(ttl)
    fig.suptitle(f"TSD lifting steady flow, M = {case.mach}, {cfd or f'alpha = {st.alpha_deg:g} deg'}, CL = {st.CL:.4f}")
    out.savefig(fig, "tsd_steady.png", "TSD steady Cp (upper / lower)")
    if len(st.residuals) and not cfd:
        write_curves(out, "tsd_residual", np.arange(1, len(st.residuals) + 1), {"residual": st.residuals},
                     "Newton residual", "iteration", "residual", logy=True)
    if len(alphas) > 1:
        fig, ax = plt.subplots(1, 3, figsize=(15, 4))
        cmap = plt.get_cmap("viridis")
        for i, r in enumerate(res):
            c = cmap(i / max(1, len(res) - 1))
            ax[0].plot(xi[0], r.cp[0], color=c, label=f"{r.alpha_deg:g} deg")
            ax[0].plot(xi[0], r.cp_lower[0], color=c, ls="--")
        ax[0].axhline(st.cp_star, color="k", ls=":", lw=0.8)
        ax[0].invert_yaxis(); ax[0].set_xlabel("x/c"); ax[0].set_ylabel("root Cp (solid upper, dashed lower)")
        ax[0].legend(fontsize=7, ncol=2); ax[0].grid(alpha=0.3)
        ax[1].plot(A, CL, "o-"); ax[1].set_xlabel("alpha [deg]"); ax[1].set_ylabel("CL"); ax[1].grid(alpha=0.3)
        for k, ls in (("xs_upper_root", "o-"), ("xs_lower_root", "s--"), (f"xs_upper_y{jm + 1}", "o-"),
                      (f"xs_lower_y{jm + 1}", "s--")):
            ax[2].plot(A, sw[k], ls, label=k.replace("xs_", "").replace(f"y{jm + 1}", f"y = {st.y[jm]:.2f}"))
        ax[2].set_xlabel("alpha [deg]"); ax[2].set_ylabel("shock x/c"); ax[2].set_ylim(0, 1)
        ax[2].legend(fontsize=7); ax[2].grid(alpha=0.3)
        fig.suptitle(f"TSD incidence sweep, M = {case.mach}")
        out.savefig(fig, "tsd_alpha_sweep.png", "TSD incidence sweep: Cp, CL, shock positions")


def route_uvlm(out, v, base):
    from . import vlm_routes
    return vlm_routes.route_uvlm(out, v, base)


def route_freeplay(out, v, base):
    from . import ext_routes
    return ext_routes.route_freeplay(out, v, base)


def deck_card_source(out, v, key):
    """``aero_deck_ase`` / ``aero_deck_gloads``: the card of the deck the conditions came from, in the log and as
    ``deck_card`` (e.g. "ASE 1 of wing.inp") / ``deck_card_text`` (what it gave) in the summary."""
    d = v.get("_" + key)
    if not d:
        return
    out.log("From the deck: " + d["text"])
    out.summary["deck_card"] = f"{d.get('card', key)} of {d.get('file', '')}".strip()
    out.summary["deck_card_text"] = d["text"]
    if d.get("law_dropped"):
        out.summary["deck_card_law_dropped"] = True


def route_ase(out, v, base):
    from . import ext_routes
    deck_card_source(out, v, "aero_deck_ase")
    return ext_routes.route_ase(out, v, base)


def route_whirl(out, v, base):
    from . import whirl_routes
    return whirl_routes.route_whirl(out, v, base)


def route_transient(out, v, base):
    from . import transient_routes
    return transient_routes.route_transient(out, v, base)


ROUTE_FUNCS = {"modal": route_modal, "aero": route_aero, "flutter": route_flutter, "gust": route_gust,
               "trim": route_trim, "maneuver": route_maneuver, "tsd": route_tsd, "uvlm": route_uvlm,
               "freeplay": route_freeplay, "ase": route_ase, "whirl": route_whirl, "transient": route_transient}


def _route_of(values: dict):
    """The function that runs the case: the parameter study when the config has study keys, else the route."""
    from ..errors import InputError
    from .study_spec import STUDY_KEYS, is_study
    if values.get("_study"):
        from .study_routes import route_study
        return route_study
    if is_study(values):                           # values that did not come from specs.resolve
        raise InputError("The keys of a parameter study (" + ", ".join(k for k in STUDY_KEYS if k in values)
                         + ") need a config that was read without errors.", field_name="study_key")
    return ROUTE_FUNCS[values["model"]]


def _merge_station_messages(messages: list) -> list:
    """Messages "Station X: text" with the same text become one, "Stations X, Y: text", at the place of the first."""
    names, order = {}, []
    for m in dict.fromkeys(messages):
        head, sep, text = m.partition(": ")
        key = text if sep and head.startswith("Station ") else None
        if key is None or key not in names:
            order.append((m, key))
        if key is not None:
            names.setdefault(key, []).append(head[len("Station "):])
    return [m if key is None or len(names[key]) == 1 else
            f"Stations {', '.join(names[key])}: {key.replace('this cut', 'each of these cuts', 1)}" for m, key in order]


def _collect_warnings(out, caught, FlaapWarning, FlaapNotice, _warnings):
    """FlaapWarning / FlaapNotice raised by the library during the route -> log and ``summary['warnings']`` /
    ``summary['notices']`` (once each); other warnings are shown as Python would have shown them."""
    found = {"warnings": [], "notices": []}
    for w in caught:
        cat = w.category
        if not (issubclass(cat, FlaapWarning) or issubclass(cat, FlaapNotice)):
            _warnings.showwarning(w.message, cat, w.filename, w.lineno)
            continue
        found["notices" if issubclass(cat, FlaapNotice) else "warnings"].append(str(w.message))
    for key, messages in found.items():
        for msg in _merge_station_messages(messages):
            lst = out.summary.get(key)
            if not isinstance(lst, list):
                lst = [] if lst in (None, "", []) else [lst]
                out.summary[key] = lst
            if msg not in lst:
                lst.append(msg)
                out.log(f"  {'WARNING' if key == 'warnings' else 'NOTICE'}: {msg}")


def _log_warnings(out):
    """Warnings that the run only wrote to its log -> ``summary['warnings']`` (Studio and results.txt show that list,
    nobody reads the log of a run that ended well).  A line whose text the summary already has is not repeated."""
    def key(x):
        return re.sub(r"\W+", "", x)
    def entries(name):
        x = out.summary.get(name)
        return [str(m) for m in x] if isinstance(x, list) else [] if x in (None, "") else [str(x)]
    have = key(" ".join(entries("warnings") + entries("notices")))
    new = []
    for line in out.warning_lines:
        m = re.match(r"\s*(?:([^:]{1,40}): )?WARNING\b[ :]*(.*)", line, re.S)
        if not m or not key(m[2]) or key(m[2])[:60] in have:
            continue
        have += key(m[2])
        new.append((f"{m[1]}: " if m[1] else "") + m[2])
    if new:
        out.summary["warnings"] = entries("warnings") + new


def _model_facts_summary(out):
    """``summary.model``: :func:`builder.model_facts` of the case the route built (``build_case`` hands it to the
    active ``Output``), written once here for every route.  Each entry is a record ``value`` / ``unit`` / ``source``
    / ``reason`` (value ``none`` with a ``reason`` when the model does not give it).  A route with no case (or one
    that failed before the build) writes nothing; a failure of the facts never stops a run."""
    case = getattr(out, "case", None)
    if case is None or "model" in out.summary:
        return
    try:
        from .builder import model_facts
        out.summary["model"] = model_facts(case)
    except Exception as exc:                       # noqa: BLE001 - advisory
        out.log(f"  model facts not written: {type(exc).__name__}: {exc}")


def run(values: dict, base: Path, *, verbose=True, config_path: Path | None = None,
        preflight_warnings=None) -> dict:
    """Run a resolved config (see ``_run``); ``progress.txt`` ends ``state failed`` when anything escapes."""
    from . import progress as _progress
    try:
        return _run(values, base, verbose=verbose, config_path=config_path, preflight_warnings=preflight_warnings)
    except BaseException as exc:
        out = _progress.active()
        if out is not None:
            from .diagnostics import from_exception
            out.finish("failed", error=from_exception(exc))
            _progress.deactivate(out)
        raise


def _run(values: dict, base: Path, *, verbose=True, config_path: Path | None = None,
         preflight_warnings=None) -> dict:
    """Run a resolved config. Returns the results dictionary (also written to results.txt).

    ``preflight_warnings``: messages of the config check (unknown keys, plausibility ...) that are
    written to ``summary['warnings']`` ahead of the warnings of the run itself."""
    outdir = Path(values["output_dir"])
    if not outdir.is_absolute():
        outdir = (base / outdir).resolve()
    outdir = check_run_folder(outdir, config_path)      # before anything is created or cleared
    out = Output(outdir, verbose, also_json=bool(values.get("output_json", False)))
    from . import progress as _progress
    _progress.activate(out)
    try:
        out.plan(_progress.stage_plan(values))        # the stages of this route, known at its start
    except Exception:                                  # noqa: BLE001 - progress is advisory, never stops a run
        pass
    from .resolved import write_resolved_config     # re-runnable: paths relative to the file, route keys only
    write_resolved_config(values, base, outdir / "config_resolved.txt", source=config_path)
    out.file("config_resolved.txt", "config", "Resolved config")
    t0 = time.perf_counter()
    status, err, err_rec = "ok", None, None
    out.log(f"== FLAAP {values['model']}/{values['mode']}: {values.get('title', '')}")
    if values.get("export") and not values.get("_study"):
        out.kept = {}                              # the writers keep what flaap.io.export turns into files
    import warnings as _warnings
    from ..notices import FlaapNotice, FlaapWarning
    from ..structures.modal import MODE_COUNT_NOTES
    MODE_COUNT_NOTES.clear()
    with _warnings.catch_warnings(record=True) as caught:
        _warnings.simplefilter("always", FlaapWarning)
        _warnings.simplefilter("always", FlaapNotice)
        try:
            from .atmosphere_spec import air_of
            with air_of(values, base) as air:
                if air is not None:
                    out.summary["atmosphere"] = air.source
                    out.log(f"atmosphere: {air.source}, {air.limits[0]:g} to {air.limits[1]:g} m")
                _route_of(values)(out, values, base)
        except Exception as exc:                   # noqa: BLE001 - recorded in results.txt
            from .diagnostics import from_exception
            err_rec = from_exception(exc)
            if err_rec is not None:                    # an input-caused failure: its sentence and field, no traceback
                status, err = "error", err_rec["message"]
                out.log(f"ERROR: {err_rec['message']}")
                if err_rec.get("field"):
                    out.log(f"  Field: {err_rec['field']}")
                if err_rec.get("hint"):
                    out.log(f"  Example: {err_rec['hint']}")
                if os.environ.get("FLAAP_DEBUG") or (type(exc) is ValueError and not err_rec.get("field")):
                    # set FLAAP_DEBUG=1 to see the traceback as well; always there when no setting is known
                    out.log(traceback.format_exc())
            else:
                status, err = "error", f"{type(exc).__name__}: {exc}"
                out.log(traceback.format_exc())
        finally:
            from .. import gust as _gust
            _gust.ACTIVE_PROFILE = None            # gust_shape of this run only (flaap.gust_shapes.setup_gust)
    _collect_warnings(out, caught, FlaapWarning, FlaapNotice, _warnings)
    _log_warnings(out)
    if MODE_COUNT_NOTES:                           # fewer modes than nmodes asked for (B-11 / B-14)
        out.summary["n_modes_requested"] = MODE_COUNT_NOTES[-1][0]
        out.summary["n_modes_returned"] = MODE_COUNT_NOTES[-1][1]
        MODE_COUNT_NOTES.clear()
    if (values["model"], values["mode"]) != ("aero", "heating"):               # heating reads no structure
        _model_facts_summary(out)                  # summary.model: the facts of the built model, once, for every route
    if preflight_warnings:                         # config-check warnings go first in summary['warnings']
        lst = out.summary.get("warnings")
        lst = [] if lst in (None, "", []) else (lst if isinstance(lst, list) else [lst])
        pre = [f"Before the run: {m}" for m in dict.fromkeys(str(m) for m in preflight_warnings)]
        out.summary["warnings"] = pre + [m for m in lst if m not in pre]
    if values.get("export") and status == "ok" and not values.get("_study"):
        try:                                       # key ``export``: VTK / Tecplot / OP4 / MAT / NPZ files
            from ..io.export import run_exports
            run_exports(out, values)
        except Exception as exc:                   # noqa: BLE001 - the route result stays valid
            out.log(f"  export failed: {type(exc).__name__}: {exc}\n{traceback.format_exc()}")
            out.summary["export_error"] = f"{type(exc).__name__}: {exc}"
    from ..load_cases import write_manifest
    try:
        write_manifest(out, values, base, status)
    except (ValueError, TypeError, KeyError, OSError) as exc:
        out.summary["manifest_error"] = str(exc)
        out.log(f"  WARNING: case manifest failed: {exc}")
    res = {"title": values.get("title", values["model"]), "model": values["model"], "mode": values["mode"],
           "status": status, "error": err, "elapsed_s": round(time.perf_counter() - t0, 2),
           "created": time.strftime("%Y-%m-%d %H:%M:%S"), "config": str(config_path) if config_path else None,
           "output_dir": str(outdir),
           "summary": out.summary, "artifacts": out.artifacts}
    if err_rec is not None:                        # input-caused failure: the field to change (results.txt)
        for k, key in (("error_field", "field"), ("error_hint", "hint"), ("error_code", "code")):
            if err_rec.get(key):
                res[k] = err_rec[key]
    try:
        if status == "ok":                         # a failed run keeps the stage it failed in (progress.txt)
            out.stage("Writing results")
        write_result(outdir / "results.txt", "results", res, res["title"])
        if out.also_json:
            (outdir / "results.json").write_text(json.dumps(res, indent=2, allow_nan=False, default=_num),
                                                 encoding="utf-8")
        out.log(f"== {status} in {res['elapsed_s']} s -> {outdir}")
    finally:
        out.finish("finished" if status == "ok" else "failed", error=err_rec)
        _progress.deactivate(out)
        out.close()
    return res
