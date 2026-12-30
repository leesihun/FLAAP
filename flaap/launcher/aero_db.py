"""Run-time side of the unsteady-aerodynamics database keys (:mod:`flaap.launcher.aero_db_spec`).

* :func:`dlm_aero_model` - the DLM :class:`~flaap.aero.gaf.AeroModel` of a case with the on-disk AIC cache
  (``aero_cache``) and the steady AIC correction (``aic_correction``) attached.  Without these keys it is exactly
  ``AeroModel(mesh, modes, mach, bref)``.
* :func:`gaf_table_db` - wraps ``runner._gaf_table``: stored tables (``gaf_file``, ``qhh_file``), the GAF-table
  cache of the non-DLM methods (``aero_cache``) and ``gaf_save``.

Relative paths are relative to the config folder (``Case.extra['config_dir']``, set by ``builder.build_case``).
"""
from __future__ import annotations

import hashlib
import io
import json
import time
import warnings
from pathlib import Path

import numpy as np

from ..aero.shared import current
from ..errors import InputError
from ..io.results_txt import KINDS, read_result
from ..notices import FlaapNotice, FlaapWarning, warn

DB_KEYS = ("gaf_save", "gaf_file", "qhh_file", "aero_cache")
REUSE_MODELS = ("flutter", "gust", "tsd")
TABLE_CACHE_METHODS = ("sonic", "zona7", "machbox", "piston", "tsd")
TABLE_CACHE_VERSION = "gaf-table-5"
CORRECTABLE = ("dlm", "zona7")          # aero methods whose AeroModel operator D(k) the aic_correction acts on
CORRECTABLE_BODIES = ("zona6", "zona7")  # with bodies: the wing part of the wing-body model (wing_operator)


_OFF = ("", "none", "false", "no", "off", "0")
_ON = ("auto", "true", "yes", "on", "1")


def _set(v, key) -> bool:
    """The key is given and not an off-switch (none / false / no / off / 0): a switch value is never a file name."""
    x = v.get(key)
    return x is not None and str(x).strip().lower() not in _OFF


def _auto(v, key) -> bool:
    """``auto`` or an on-switch (true / yes / on / 1): the file goes into the run's output folder, not beside the
    config (a path named ``true`` next to the config was written before)."""
    return str(v.get(key)).strip().lower() in _ON


def _corr(v) -> bool:
    return str(v.get("aic_correction", "none") or "none").strip().lower() != "none"


def active(v: dict) -> bool:
    """True when a key of the GAF database or the AIC correction is set (the plain GAF construction is used
    otherwise)."""
    return any(_set(v, k) for k in DB_KEYS) or _corr(v) or _in_memory(v)


def _in_memory(v) -> bool:
    """The GAF table of this run is shared with the other runs of a study (:mod:`flaap.aero.shared`; the DLM shares
    its influence matrices itself, and ``aero_cache`` keeps the tables on disk)."""
    return (current() is not None and not _set(v, "aero_cache") and "zona7_fixed_cylinder" not in v
            and str(v.get("aero_method")) in TABLE_CACHE_METHODS)


def _cfg_path(case, key) -> Path:
    p = Path(str(case.values[key]))
    if p.is_absolute():
        return p
    return Path(case.extra.get("config_dir", Path.cwd())) / p


def cache_dir(out, case) -> Path:
    if _auto(case.values, "aero_cache"):
        return out.dir.parent / "aero_cache"
    return _cfg_path(case, "aero_cache")


def _artifact(out, name, kind, title):
    if not any(a.get("file") == name for a in out.artifacts):
        out.file(name, kind, title)


# ----------------------------------------------------------------- DLM model: cache + correction
def dlm_aero_model(out, case):
    from ..aero.gaf import AeroModel
    v = case.values
    meth = str(v.get("aic_correction", "none") or "none").lower()
    use_cache = _set(v, "aero_cache")
    if not use_cache and meth == "none":
        return AeroModel(case.mesh, case.modes, case.mach, case.bref)
    prov = None
    if use_cache:
        from ..aero.gaf_io import DiskAIC
        prov = DiskAIC(case.mesh, case.mach, case.bref, cache_dir(out, case), log=out.log)
    am = AeroModel(case.mesh, case.modes, case.mach, case.bref, aic_provider=prov)
    if meth != "none":
        am.correction = correction_for(out, case, am, meth)
    if prov is not None:
        am._disk_aic = prov
    return am


def attach_body_correction(out, case, zm):
    """``aic_correction`` of a wing-body model: the factors act on the wing boxes in the presence of the bodies
    (``zm.wing_operator``); the target is the loading of the wing with the body."""
    v = case.values
    if not _corr(v) or zm.mesh is None:
        return
    zm.correction = correction_for(out, case, _BodyWing(case, zm), str(v["aic_correction"]).strip().lower())
    out.log("  aic_correction with bodies: the wing boxes are corrected to the loading of the wing with the body; the "
            "body has no factors of its own and sees the corrected wing pressures")


class _BodyWing:
    """The wing of a wing-body model for :func:`correction_for`."""

    def __init__(self, case, zm):
        self.case, self.zm = case, zm
        self.aic = zm.wing_operator
        self.inside = np.asarray(zm.interior, bool)

    def rigid(self, kind: str, symmetry: str):
        """``(mesh, D(k), p(k, x_ref))`` of a unit rigid motion under ``symmetry``."""
        import copy
        import dataclasses
        zm, mesh = self.zm, self.case.mesh
        if symmetry != getattr(mesh, "symmetry", "none"):
            from .runner import zona6_model
            mesh = copy.copy(mesh)
            z = dict(self.case.extra["zona6"], bodies=copy.copy(self.case.extra["zona6"]["bodies"]))
            mesh.symmetry = z["bodies"].symmetry = symmetry
            zm = zona6_model(dataclasses.replace(self.case, mesh=mesh, extra=dict(self.case.extra, zona6=z)),
                             lambda *_: None)
        return mesh, zm.wing_operator, lambda k, x: zm.rigid_pressure(k, x, kind)

    def column(self, j: int):
        """Computed dCp of column ``j`` of the case as a function of k."""
        return lambda k: self.zm.solve(k, gust=False)[2][:, j]


#: names of the columns that are neither modes of the structure nor controls
RIGID_COLUMNS = ("plunge", "pitch", "roll", "sway", "yaw", "alpha", "beta", "pitch_rate", "roll_rate", "yaw_rate", "jig")
#: words of aic_correction_modes that stand for several columns
COLUMN_GROUPS = ("all", "elastic", "rigid", "controls", "gust")


def _structural(case) -> list:
    return [str(n) for n in case.names if str(n) not in case.controls]


def mode_name(case, x, key: str) -> str:
    """Column name of a mode number (order of the mode table) or of a mode / control name of the case."""
    names = _structural(case)
    try:
        i = int(str(x))
    except ValueError:
        low = {n.lower(): n for n in names + [str(c) for c in case.controls]}
        if str(x).lower() in low:
            return low[str(x).lower()]
        from . import words_spec as W
        raise InputError(f"{W.label(key)}: this case has no mode or control named {x}.", field_name=key,
                         hint=f"a mode number 1 to {len(names)}" + (
                             ", or a control: " + ", ".join(map(str, case.controls)) if case.controls else "")) from None
    if not 1 <= i <= len(names):
        from . import words_spec as W
        raise InputError(f"{W.label(key)}: there is no mode {i}; this case has {len(names)} modes.", field_name=key,
                         hint=f"a mode number 1 to {len(names)}")
    return names[i - 1]


class _Columns:
    """Columns the correction acts on (``aic_correction_modes``); rigid = every column that is not a mode of the structure,
    a control or the gust, and the modes at zero frequency."""

    def __init__(self, case, picked):
        words = {str(x).lower() for x in picked}
        self.structural = set(_structural(case))
        self.controls = {str(c) for c in case.controls}
        self.rigid = "rigid" in words
        self.names = {"gust"} if "gust" in words else set()
        if "controls" in words:
            self.names |= self.controls
        f = getattr(case.modal, "freq_hz", None)
        f = np.zeros(0) if f is None else np.atleast_1d(np.asarray(f, float))
        still = {n for n, x in zip(_structural(case), f) if x <= 1e-3 * f.max()} | (self.structural & set(RIGID_COLUMNS))
        if "elastic" in words:
            self.names |= self.structural - still
        if self.rigid:
            self.names |= still
        for x in picked:
            s = str(x).lower()
            if s in RIGID_COLUMNS:
                self.names.add(s)
            elif s not in COLUMN_GROUPS:
                self.names.add(mode_name(case, x, "aic_correction_modes"))

    def __contains__(self, name):
        n = str(name)
        return n in self.names or (self.rigid and n != "gust" and n not in self.structural and n not in self.controls)


def corrected_columns(case):
    """``aic_correction_modes`` of the case; None = every column."""
    x = case.values.get("aic_correction_modes", "all")
    x = x if isinstance(x, (list, tuple)) else str(x).replace(",", " ").split()
    if not x or any(str(i).lower() == "all" for i in x):
        return None
    return _Columns(case, x)


def _target_motion(case, am):
    """The motion the target loading belongs to: ``D(k)``, normalwash ``w(k, x_ref)`` or pressure ``p(k, x_ref)`` of the
    uncorrected model.  Pitch and sideslip are solved with their own symmetry condition, whatever the run has."""
    from types import SimpleNamespace

    from ..aero import aic_correction as AC
    motion = str(case.values.get("aic_correction_motion", "pitch") or "pitch").strip()
    mesh, bref = case.mesh, float(case.bref)
    inside = getattr(am, "inside", None)
    wash = pres = None
    sym = getattr(mesh, "symmetry", "none")
    if motion.lower() in AC.MOTIONS:
        motion = motion.lower()
        sym = AC.motion_symmetry(motion, sym)
        if inside is not None:
            twin, D, pres = am.rigid("pitch" if motion == "pitch" else "yaw", sym)
        else:
            twin, D = am.twin(sym) if sym != getattr(mesh, "symmetry", "none") else (mesh, am.aic)
            wash = lambda k, x: AC.motion_normalwash(twin, motion, k, bref, x)          # noqa: E731
        label, unit = motion, AC.MOTIONS[motion]
    else:
        if getattr(am, "modes", None) is None and inside is None:
            raise InputError("The flutter margin of a design loop cannot take the correction from a mode: the modes change "
                             "with the design.", field_name="aic_correction_motion", hint="aic_correction_motion pitch")
        label = mode_name(case, motion, "aic_correction_motion")
        names = [str(n) for n in (case if inside is not None else am).modes.names]
        if label not in names:
            raise InputError(f"The motion {label} of aic_correction_motion is not among the aerodynamic columns of this run.",
                             field_name="aic_correction_motion", hint="aic_correction_motion pitch")
        j, D = names.index(label), am.aic
        if inside is not None:
            f = am.column(j)
            pres = lambda k, x: f(k)                                                    # noqa: E731
        else:
            wash = lambda k, x: am.normalwash(k)[:, j]                                  # noqa: E731
        unit = "rad of the control" if label in case.controls else "unit generalized coordinate"
    s = AC.physical_jump(mesh, sym)
    if np.any(s != 1.0):                             # centreline boxes: factors from the physical pressure jump
        D0, p0 = D, pres
        D = lambda k: D0(k) / s[None, :]                                                # noqa: E731
        pres = None if p0 is None else (lambda k, x: s * p0(k, x))
    return SimpleNamespace(aic=D, wash=wash, pressure=pres, inside=inside, label=label, unit=unit)


def correction_for(out, case, am, meth):
    """The :class:`~flaap.aero.aic_correction.AICCorrection` of the case at its Mach number (computed once per
    Mach and method; the report ``aic_correction.txt`` lists every Mach of the run)."""
    from ..aero import aic_correction as AC
    v = case.values
    src = str(v.get("aic_correction_source", "file")).lower()
    lvl = str(v.get("aic_correction_level", "strip")).lower()
    wmin = float(v.get("aic_correction_min", 0.2))
    wmax = float(v.get("aic_correction_max", 5.0))
    store = case.extra.setdefault("_aic_corrections", {})
    unst = str(v.get("aic_correction_unsteady", "none") or "none").lower()
    key = (round(float(case.mach), 9), meth, src, lvl, wmin, wmax, str(v.get("aic_correction_motion", "pitch")),
           str(v.get("aic_correction_modes", "all"))) + ((unst,) if unst != "none" else ())
    if key in store:
        return store[key]
    t0 = time.perf_counter()
    mo = _target_motion(case, am)
    if unst == "linear":
        return _unsteady_correction(out, case, mo, meth, src, lvl, wmin, wmax, store, key, t0)
    if src == "tsd":
        target = _tsd_target(out, case)
    else:
        path = _cfg_path(case, "aic_correction_file")
        target = AC.target_for_mach(AC.read_targets(path, n_boxes=case.mesh.n), float(case.mach), path)
    if lvl == "box" and target.level != "box":
        raise ValueError("aic_correction_level box needs a per-box target (table boxes)")
    if lvl == "strip" and target.level == "box":
        # strip fit of a box target: its sectional cl_alpha / x_cp on the DLM strips
        geo = AC.strip_geometry(case.mesh)
        cl, xcp, _ = AC.strip_coefficients(case.mesh, target.box_dcp, geo)
        sid = geo["surface"]
        target = AC.CorrectionTarget(target.mach, coord="eta", surface=sid, pos=geo["eta"], cl_alpha=cl, x_cp=xcp,
                                     source=target.source)
    D0 = np.real(mo.aic(0.0))                    # before the correction is attached
    corr = AC.compute_correction(case.mesh, D0, target, meth, wmin=wmin, wmax=wmax, inside=mo.inside,
                                 pressure=None if mo.pressure is None else mo.pressure(0.0, 0.0),
                                 wash=None if mo.wash is None else mo.wash(0.0, 0.0))
    if corr.D0 is not None:
        corr.D0 = np.real(am.aic(0.0))           # additive: the increment of the run's own matrix
    s = corr.report["summary"]
    out.log(f"AIC correction ({meth}, {lvl} level, target {target.source}) at M = {case.mach:g}: factors "
            f"{s['factor_min']:.4g} ... {s['factor_max']:.4g}; {_slope(mo)} {_computed(mo)} {s['CLalpha_dlm']:.4f} -> corrected "
            f"{s['CLalpha_corrected']:.4f} (target {s['CLalpha_target']:.4f}) per {mo.unit}; {s['limited']} factors at a "
            f"limit, {s['guarded']} boxes left uncorrected ({time.perf_counter() - t0:.1f} s)")
    return _keep_correction(out, case, corr, wmin, wmax, store, key, mo)


def _unsteady_correction(out, case, mo, meth, src, lvl, wmin, wmax, store, key, t0):
    """``aic_correction_unsteady linear``: complex factors W(k) fitted at the target k (FLAAP's own
    generalisation, :func:`flaap.aero.aic_correction.compute_unsteady_correction`)."""
    from ..aero import aic_correction as AC
    v = case.values
    if src == "tsd":
        ks = v.get("aic_correction_k_list")
        if ks is None:
            raise ValueError("aic_correction_unsteady linear with aic_correction_source tsd needs "
                             "aic_correction_k_list")
        target = _tsd_target(out, case, k_list=[float(x) for x in (ks if isinstance(ks, list) else [ks])])
    else:
        path = _cfg_path(case, "aic_correction_file")
        target = AC.unsteady_target_for_mach(AC.read_unsteady_targets(path, n_boxes=case.mesh.n),
                                             float(case.mach), path)
    if lvl == "box" and target.level != "box":
        raise ValueError("aic_correction_level box needs a per-box target (table boxes_unsteady)")
    if lvl == "strip" and target.level == "box":
        target = AC.unsteady_box_to_strips(case.mesh, target)
    corr = AC.compute_unsteady_correction(case.mesh, mo.aic, target, meth, float(case.bref), wmin=wmin, wmax=wmax,
                                          pressure=mo.pressure, inside=mo.inside, wash=mo.wash)
    s = corr.report["summary"]
    fq = corr.report["frequencies"]
    out.log(f"AIC correction ({meth}, {lvl} level, unsteady linear in k, target {target.source}) at M = "
            f"{case.mach:g}: k {', '.join(f'{x:g}' for x in s['k_list'])}; |W| {s['factor_min']:.4g} ... "
            f"{s['factor_max']:.4g}, phase {np.min(fq['W_phase_min_deg']):.1f} ... "
            f"{np.max(fq['W_phase_max_deg']):.1f} deg; {_slope(mo)}(k0) {_computed(mo)} {s['CLalpha_dlm']:.4f} -> corrected "
            f"{s['CLalpha_corrected']:.4f} (target {s['CLalpha_target']:.4f}) per {mo.unit}; {s['limited']} factors at a "
            f"limit, {s['guarded']} boxes left uncorrected ({time.perf_counter() - t0:.1f} s)")
    return _keep_correction(out, case, corr, wmin, wmax, store, key, mo)


def _slope(mo) -> str:
    return "CL_alpha" if mo.label == "pitch" else f"mean dCp of {mo.label}"


def _computed(mo) -> str:
    """What the uncorrected lift slope in the log belongs to."""
    return "computed" if mo.inside is None else "of the wing outside the body"


def _keep_correction(out, case, corr, wmin, wmax, store, key, mo):
    from ..aero import aic_correction as AC
    corr.columns = corrected_columns(case)
    if corr.columns is not None:
        cols = [str(n) for n in case.modes.names] + ["gust"]
        on = [n for n in cols if n in corr.columns]
        out.log(f"  aic_correction_modes: corrected {', '.join(on) or 'no column of this run'}; computed "
                f"{', '.join(n for n in cols if n not in on) or 'none'}")
    if mo.label != "pitch" or corr.columns is not None:
        s = corr.report["summary"]
        s["motion"], s["values_per"] = mo.label, mo.unit
        if corr.columns is not None:
            s["corrected"] = ", ".join(on) or "none"
    if corr.n_limited:
        from ..notices import warn
        warn(f"aic_correction at M = {case.mach:g}: {corr.n_limited} of {case.mesh.n} correction factors hit the "
             f"limits [{wmin:g}, {wmax:g}]; the corrected steady loading does not reach the target there (see "
             "aic_correction.txt)")
    store[key] = corr
    reps = getattr(out, "_aic_reports", None)
    if reps is None:
        reps = out._aic_reports = {}
    reps[round(float(case.mach), 9)] = corr.report
    if getattr(out, "dir", None) is None:            # headless (flaap.margin): no files
        return corr
    AC.write_report(out.dir / "aic_correction.txt", [reps[m] for m in sorted(reps)])
    _artifact(out, "aic_correction.txt", "data", "steady AIC correction factors")
    summ = out.summary.setdefault("aic_correction", {})
    for i, m in enumerate(sorted(reps), 1):
        summ[f"set{i}"] = {k: reps[m]["summary"][k] for k in ("mach", "method", "level", "source", "factor_min",
                                                            "factor_max", "limited", "guarded", "CLalpha_dlm",
                                                            "CLalpha_target", "CLalpha_corrected")}
        summ[f"set{i}"].update({k: reps[m]["summary"][k] for k in ("motion", "corrected") if k in reps[m]["summary"]})
        if "unsteady" in reps[m]["summary"]:
            summ[f"set{i}"].update({k: reps[m]["summary"][k] for k in ("unsteady", "k_list")})
    return corr


class _Headless:
    """Stand-in for the launcher Output of :func:`correction_for` in the headless margin API (log only)."""
    dir = None

    def __init__(self, log):
        self.log = log
        self.summary = {}
        self.artifacts = []


def headless_correction(case, log=print):
    """``aic_correction`` of a case for :mod:`flaap.margin`: ``None`` without the key, else a function
    ``(D, mach, k, dlm) -> corrected D`` (correction factors computed once per Mach from the steady DLM AIC of
    ``dlm`` and the target of the case, as in a launcher run)."""
    import dataclasses
    v = case.values
    if not _corr(v):
        return None
    if str(v.get("aero_method", "dlm")) != "dlm":
        raise ValueError(f"margin: aic_correction needs aero_method dlm (the margin API solves the DLM); the case "
                         f"has {v.get('aero_method')}")
    meth = str(v["aic_correction"]).lower()
    out = _Headless(log)

    class _D0:
        def __init__(self, dlm):
            self.dlm = dlm

        def aic(self, k):
            return self.dlm.aic(k, case.bref)

        def twin(self, symmetry):
            from ..aero.gaf import AeroModel
            return AeroModel(case.mesh, None, self.dlm.mach, case.bref, dlm=self.dlm).twin(symmetry)

    if corrected_columns(case) is not None:
        raise InputError("The flutter margin of a design loop corrects every column.", field_name="aic_correction_modes",
                         hint="remove aic_correction_modes")

    def apply(D, mach, k, dlm):
        cM = dataclasses.replace(case, mach=float(mach))
        return correction_for(out, cM, _D0(dlm), meth).apply(D, k)
    return apply


def _tsd_target(out, case, k_list=None):
    from ..aero.aic_correction import tsd_strip_target, tsd_unsteady_strip_target
    from .builder import tsd_thickness
    v = case.values
    if case.mach >= 1.0:
        raise ValueError("aic_correction_source tsd needs mach < 1")
    surfs = getattr(case.mesh, "surfaces", [])
    if len(surfs) != 1 or getattr(case.mesh, "symmetry", "none") != "symmetric":
        raise ValueError("aic_correction_source tsd needs one planar half wing with symmetry symmetric (the TSD "
                         f"solver); the aero mesh has {len(surfs)} surfaces, symmetry {case.mesh.symmetry}")
    grid = {}
    g = v.get("aic_correction_tsd_grid")
    if g is not None:
        nx, ny, nz = (int(float(x)) for x in (g if isinstance(g, list) else [g]))
        grid = {"nchord": nx, "nspan": ny, "nz": nz}         # TSDSolver names (builder.tsd_grid_options)
    th_spec = v.get("aic_correction_thickness")
    th = tsd_thickness(th_spec)
    if k_list is not None:
        out.log(f"AIC correction target: TSD harmonic pitch at M = {case.mach:g}, k {k_list}, thickness "
                f"{th_spec or 'flat'}, grid {grid or 'default'}")
        return tsd_unsteady_strip_target(surfs[0], float(case.mach), float(case.bref), k_list, thickness=th,
                                         grid=grid, log=out.log)
    out.log(f"AIC correction target: TSD steady solution at M = {case.mach:g}, thickness {th_spec or 'flat'}, "
            f"grid {grid or 'default'}")
    return tsd_strip_target(surfs[0], float(case.mach), float(case.bref), thickness=th, grid=grid, log=out.log)


# ----------------------------------------------------------------- GAF tables: reuse / cache / save
def gaf_table_db(out, case, keep_cp, inner):
    """``runner._gaf_table`` with the database keys (``inner`` is ``runner._gaf_table``)."""
    v = case.values
    flag = "_aero_db_inner"
    if case.extra.get(flag):
        return inner(out, case, keep_cp)
    model = str(v.get("model"))
    if model in REUSE_MODELS and (_set(v, "gaf_file") or _set(v, "qhh_file")):
        return _stored_table(out, case, keep_cp)
    am_ = str(v.get("aero_method"))
    bodies = "zona6" in case.extra
    if _corr(v) and am_ not in (CORRECTABLE_BODIES if bodies else CORRECTABLE + ("zona6",)):
        raise ValueError(f"aic_correction corrects the influence matrix of the DLM / zona6 (M < 1) or of zona7 (M > 1); "
                         f"this case runs aero_method {am_}{' with bodies' if bodies else ''}: set aero_method auto or "
                         "remove aic_correction")
    if _corr(v) and bodies and str(v.get("aic_correction_source", "file")).lower() != "file":
        raise ValueError("aic_correction with bodies needs aic_correction_source file: the TSD target is the loading of "
                         "the wing alone")
    if _corr(v) and bodies and v.get("tsd_interaction"):
        raise ValueError("aic_correction with bodies and tsd_interaction cannot be combined: use one of them")
    if _corr(v) and am_ == "zona7" and str(v.get("aic_correction_source", "file")).lower() != "file":
        raise ValueError("aic_correction with aero_method zona7 needs aic_correction_source file (the TSD target "
                         "is subsonic)")
    case.extra[flag] = True
    from ..aero.gaf import AeroModel
    meth = str(v.get("aic_correction", "none")).lower()
    if _corr(v) and am_ == "zona7" and not bodies:    # (with bodies: attach_body_correction) the zona7 AeroModel is built inside supersonic_panel: attach at creation
        AeroModel.correction_factory = lambda m: correction_for(out, case, m, meth)
    try:
        cached = _set(v, "aero_cache") or _in_memory(v)
        tab = _table_cache(out, case, keep_cp, inner) if cached else inner(out, case, keep_cp)
    finally:
        case.extra.pop(flag, None)
        AeroModel.correction_factory = None
    if _set(v, "gaf_save"):
        save_table(out, case, tab)
    return tab


def _ncols(case):
    return int(case.modes.h_f.shape[1]) if case.modes is not None else len(case.names)


def _freq(case):
    f = getattr(case.modal, "freq_hz", None)
    return None if f is None else [float(x) for x in np.atleast_1d(f)]


def _body_pressures(out, case, tab):
    """The body results of a stored wing-body table, as ``runner._body_table`` leaves them: the panel model of the
    case (geometry only, nothing is solved) with the stored pressures.  False when they do not fit the case."""
    from ..loads import zona6_body_info
    from .runner import zona6_model
    stored = getattr(tab, "stored_body_cp", None)
    if stored is None:
        return False
    zm = zona6_model(case, out.log)
    if stored[0].shape != (len(tab.k), zm.bodies.n, len(tab.names)):
        return False
    zm.body_cp, zm.body_cpg = stored
    case.extra["zona6_model"] = zm
    tab.zona6_bodies = zona6_body_info(zm, getattr(case.modal, "nodes", None))
    return True


def _check_pressures(out, case, tab, key, path, note):
    """Gust loads are integrated from the panel pressures: attach / check those of a stored table."""
    from .aero_db_spec import needs_pressures, no_pressures
    if tab.cp is not None and (tab.cp.shape[1] != case.mesh.n
                               or ("zona6" in case.extra and not _body_pressures(out, case, tab))):
        tab.cp = tab.cpg = None
        note = "they belong to another panel model"
    if tab.cp is not None:
        return
    want = needs_pressures(case.values)
    msg, hint = no_pressures(key, path.name, note, want)
    if want:
        raise InputError(msg, field_name=key, hint=hint)
    warn(msg)


def _stored_table(out, case, keep_cp=True):
    from ..aero import gaf_io as G
    v = case.values
    nm = _ncols(case)
    k_list = None
    if "k_list" in v:
        from .builder import k_values
        k_list = k_values(v)
    method = str(v.get("aero_method", "dlm"))
    if _set(v, "gaf_file"):
        path = _cfg_path(case, "gaf_file")
        sets = G.load_gaf(path)
        if str(v.get("gaf_mach_interp", "none")).lower() == "linear" and not any(
                abs(float(t.mach) - float(case.mach)) <= 1e-9 for t, _ in sets):
            tab, meta = mach_interp(sets, float(case.mach), f"gaf_file {path}")
            out.log(f"gaf_mach_interp linear: M = {float(case.mach):g} from the stored tables at M = "
                    f"{meta['interpolated_from'][0]:g} and {meta['interpolated_from'][1]:g}")
        else:
            tab, meta = G.select_set(sets, float(case.mach), f"gaf_file {path}")
        warns = G.check_table(tab, meta, nm=nm, bref=float(case.bref), mach=float(case.mach), k_list=k_list,
                              mesh=case.mesh, modes=case.modes,
                              freq_hz=_freq(case), symmetry=getattr(case.mesh, "symmetry", None),
                              what=f"gaf_file {path.name}", section_hash=_section_hash(case))
        tab.source_metadata = meta
        what = f"gaf_file {path}"
        if meta.get("method") and str(meta["method"]) != method:
            warns.append(f"gaf_file: the tables were computed with aero_method {meta['method']}, the config has "
                         f"{method} (the stored tables are used)")
    else:
        path = _cfg_path(case, "qhh_file")
        if "qhh_k_list" not in v:
            from . import words_spec as W
            raise ValueError(f"The {W.label('qhh_file')} needs the {W.label('qhh_k_list')} (the reduced frequencies of the "
                             "QHH matrices)")
        kq = v["qhh_k_list"] if isinstance(v["qhh_k_list"], list) else [v["qhh_k_list"]]
        qm = float(v.get("qhh_mach", case.mach))
        if abs(qm - float(case.mach)) > 1e-9:
            raise ValueError(f"qhh_mach {qm:g} differs from mach {case.mach:g}")
        tab = G.read_qhh_op4(path, [float(k) for k in kq], qm, float(case.bref), names=list(case.modes.names)
                             if case.modes is not None else case.names, nm=nm)
        warns = []
        if k_list is not None and (k_list.size != tab.k.size or not np.allclose(k_list, tab.k)):
            raise ValueError("k_list differs from qhh_k_list; remove k_list (the QHH frequencies are used)")
        what = f"qhh_file {path} (Nastran QHH, {tab.k.size} k values"
        what += ", with QHG gust column)" if tab.Qg is not None else ", no gust column)"
    for w in warns:
        warn(w)
    if keep_cp and str(v.get("model")) == "gust":
        key = "gaf_file" if _set(v, "gaf_file") else "qhh_file"
        _check_pressures(out, case, tab, key, path, (getattr(tab, "source_metadata", None) or {}).get("pressures_note"))
    out.log(f"GAF table read from {what}: {tab.k.size} k values {float(tab.k[0]):g} ... {float(tab.k[-1]):g}, "
            f"{nm} columns, M = {float(tab.mach):g} (no aerodynamic solve"
            f"{'' if tab.cp is None else '; with the panel pressures'})")
    out.summary["gaf_source"] = str(path.name)
    return tab


def mach_interp(sets, mach: float, what: str):
    """GAF table at ``mach`` from the two stored sets that bracket it (``gaf_mach_interp linear``):
    Q(k; M) = (1 - w) Q(k; M1) + w Q(k; M2), w = (M - M1) / (M2 - M1), elementwise on the complex Q (real and
    imaginary parts) at each stored k, and the same for the gust column.  Both sets must have the same k list,
    bref, mode names, aero method, aero mesh and mode shapes; M1 and M2 must lie on the same side of M = 1 (the
    linear potential kernels change type there) and M must lie between them (no extrapolation)."""
    from ..aero.gaf import GAFTable
    lo = [s for s in sets if float(s[0].mach) < mach]
    hi = [s for s in sets if float(s[0].mach) > mach]
    have = ", ".join(f"{float(t.mach):g}" for t, _ in sets)
    if not lo or not hi:
        raise ValueError(f"{what}: gaf_mach_interp: mach {mach:g} is outside the stored Mach range ({have}); "
                         "the tables are interpolated, never extrapolated: compute this Mach with gaf_save")
    (t1, m1), (t2, m2) = max(lo, key=lambda s: float(s[0].mach)), min(hi, key=lambda s: float(s[0].mach))
    M1, M2 = float(t1.mach), float(t2.mach)
    if (M1 - 1.0) * (M2 - 1.0) <= 0.0 or mach == 1.0:
        raise ValueError(f"{what}: gaf_mach_interp: mach {mach:g} lies between the stored M = {M1:g} and {M2:g}, "
                         "across M = 1 (subsonic and supersonic kernels differ in kind); no interpolation there")
    k1, k2 = np.asarray(t1.k, float), np.asarray(t2.k, float)
    bad = []
    if k1.shape != k2.shape or not np.allclose(k1, k2, rtol=1e-12, atol=0.0):
        bad.append("k list")
    if np.asarray(t1.Q).shape != np.asarray(t2.Q).shape:
        bad.append("mode count")
    if abs(float(t1.bref) - float(t2.bref)) > 1e-12 * max(abs(float(t1.bref)), 1.0):
        bad.append("bref")
    if [str(n) for n in t1.names] != [str(n) for n in t2.names]:
        bad.append("mode names")
    for key in ("method", "mesh_hash", "modes_hash", "symmetry", "section_hash"):
        if m1.get(key) != m2.get(key):
            bad.append({"mesh_hash": "aero mesh (zona7_control auto moves the control points with Mach: give a "
                                     "fixed zona7_control)", "modes_hash": "mode shapes"}.get(key, key))
    if (t1.Qg is None) != (t2.Qg is None):
        bad.append("gust column")
    if bad:
        raise ValueError(f"{what}: gaf_mach_interp: the stored tables at M = {M1:g} and {M2:g} differ in "
                         + ", ".join(bad) + "; they cannot be interpolated")
    w = (mach - M1) / (M2 - M1)
    Q = (1.0 - w) * np.asarray(t1.Q) + w * np.asarray(t2.Q)
    Qg = None if t1.Qg is None else (1.0 - w) * np.asarray(t1.Qg) + w * np.asarray(t2.Qg)
    tab = GAFTable(k1.copy(), Q, Qg, float(mach), float(t1.bref), [str(n) for n in t1.names],
                   sectional=t1.sectional and t2.sectional)
    mix = lambda a, b: None if a is None or b is None or a.shape != b.shape else (1.0 - w) * a + w * b   # noqa: E731
    tab.cp = mix(t1.cp, t2.cp)
    tab.cpg = None if tab.cp is None else mix(t1.cpg, t2.cpg)
    b1, b2 = getattr(t1, "stored_body_cp", None), getattr(t2, "stored_body_cp", None)
    if b1 is not None and b2 is not None and tab.cp is not None:
        tab.stored_body_cp = (mix(b1[0], b2[0]), mix(b1[1], b2[1]))
        if tab.stored_body_cp[0] is None:
            del tab.stored_body_cp
    meta = dict(m1, mach=float(mach), interpolated_from=[M1, M2], interpolation_weight=w)
    return tab, meta


def _section_hash(case):
    """Bind TSD tables to resolved physical inputs, including analytic sections and angle aliases."""
    v = case.values
    if v.get("aero_method") in ("zona6", "zona7", "sonic") and getattr(case,"extra",{}).get("zona6") is not None:
        from ..aero.gaf_io import bytes_hash
        wall = case.extra["zona6"]
        bp,bm = wall["bodies"],wall["body_modes"]
        # tables of the default method keep the hash they were stored with
        kind = "zona6-body-v1" if v["aero_method"] == "zona6" else "axis-body-v1"
        if str(v.get("body_method", "zona6")).lower() == "slender":
            kind += "-slender" + ("" if v.get("body_carry_load", True) else "-dropped")
        if v["aero_method"] != "zona6":
            kind += f"-{int(v.get('body_n_circ', 12))}"
            if v["aero_method"] == "zona7" and str(v.get("body_thickness", "off")).lower() == "shock_expansion":
                kind += "-shock-expansion"
            if bp.symmetry == "antisymmetric":                     # tube at a fin in the plane, half-body lift left out
                kind += "-2"
        for i, fl in enumerate(wall.get("flows") or []):           # base_cp is no part of the generalized forces
            if fl is not None and fl.inlet > 0.0:
                kind += f"-inlet{i}:{fl.inlet!r}:{fl.area!r}:{fl.x!r}:{fl.exit!r}"
        return bytes_hash(kind,bp.symmetry,np.asarray(bp.corners,float),
                          np.asarray(wall["interior"],bool),np.asarray(bm.d),np.asarray(bm.dx))
    if "zona7_fixed_cylinder" in v:
        from ..aero.gaf_io import bytes_hash
        return bytes_hash("zona7-cylinder-v1", np.array(v["zona7_fixed_cylinder"],float))
    if v.get("aero_method") == "piston":
        from ..aero.gaf_io import bytes_hash
        slope = getattr(case.mesh, "thickness_slope", None)
        return bytes_hash("piston-v1", str(v.get("piston_sides", 2)), str(v.get("piston_order", 2)),
                          str(v.get("piston_coefficients", "piston")),
                          np.asarray([] if slope is None else slope, float), *_deck_piston(case.mesh))
    if str(v.get("aero_method")) != "tsd" and not v.get("tsd_increment"):
        return None
    from .builder import tsd_alpha, tsd_beta, tsd_grid_options, tsd_section_field, tsd_steady_options, tsd_viscous_options
    from ..aero import gaf_io as G
    from ..aero.sections import from_deck, section_hash
    from ..aero.gaf import gust_origin
    if from_deck(v.get("tsd_sections")):
        fld, section = None, [[n, *(s.fingerprint() for s in pair)] for n, pair in
                              sorted(case.extra["aero_deck"].sections.items())]
    else:
        fld = tsd_section_field(v, case.extra.get("config_dir"))
        section = section_hash(sections=fld) if fld is not None else [
            str(v.get(k) or "flat").lower() for k in ("tsd_thickness", "tsd_camber")]
    visc = tsd_viscous_options(v)
    if visc is not None:                         # inviscid tables keep the hash they were stored with
        section = [section, repr(visc)]
    if v.get("tsd_static_q") is not None:        # the shape depends on the pressure and on the stiffness
        section = [section, float(v["tsd_static_q"]), np.asarray(case.K, float)]
    if tsd_beta(v):
        section = [section, "beta", tsd_beta(v)]
    if v.get("tsd_mean_file"):                   # the steady flow of a file replaces the sections
        section = ["file", hashlib.sha256(_cfg_path(case, "tsd_mean_file").read_bytes()).hexdigest()]
        if v.get("tsd_mean_grid"):
            section.append(hashlib.sha256(_cfg_path(case, "tsd_mean_grid").read_bytes()).hexdigest())
        section += [[k, v[k]] for k in ("tsd_mean_axes", "tsd_mean_scale", "tsd_mean_shift") if v.get(k) is not None]
    return "tsd5_" + G.bytes_hash(v.get("tsd_increment"), bool(v.get("tsd_interaction")),
                                  v.get("tsd_interaction_rank"), bool(v.get("tsd_panel_loads")), section, float(tsd_alpha(v)), tsd_grid_options(v), tsd_steady_options(v),
                                  G.mesh_hash(case.mesh), float(gust_origin(case.mesh)),
                                  {k: v[k] for k in v if k.startswith(("incidence", "twist", "airfoil"))})


def table_metadata(case, tab):
    from ..aero import gaf_io as G
    if hasattr(tab, "source_metadata"):
        return tab.source_metadata
    v = case.values
    method = str(v.get("aero_method", "dlm"))
    meta = G.table_meta(tab, case.mesh, case.modes, method, _freq(case), section_hash=_section_hash(case))
    if case.extra.get("_aic_corrections") and v.get("aic_correction") not in (None, "none"):
        meta["method"] = f"{method}+aic_correction {v.get('aic_correction')}"
    return meta


def replaced_table(out, case, keep_cp, inner):
    """GAF table with the matrices / entries of ``gaf_replace_file`` in place of the computed ones."""
    from ..aero.gaf_replace import read_blocks, replace
    from .aero_db_spec import _floats, replace_files
    v = case.values
    case.extra["_gaf_replace_inner"] = True
    try:
        tab = inner(out, case, keep_cp)
    finally:
        case.extra.pop("_gaf_replace_inner", None)
    ks, ms = (None if v.get(k) is None else [float(x) for x in _floats(v[k])]
              for k in ("gaf_replace_k", "gaf_replace_mach"))
    blocks, base = [], Path(case.extra.get("config_dir", Path.cwd()))
    for f in replace_files(v):
        blocks += read_blocks(base / f, ks, ms)
    scale = getattr(case.extra.get("file_modal"), "file_scales", (1.0, 1.0))[0] ** 3
    new, rep = replace(tab, blocks, case, scale=scale, symmetry=getattr(case.mesh, "symmetry", None),
                       controls=list(case.controls))
    nk = int(np.size(tab.k))
    for n in rep.notes:
        out.log(f"gaf_replace_file: {n}")
    if not rep.kinds:
        why = (f"they are for Mach {', '.join(f'{m:g}' for m in sorted(rep.skipped_mach))}" if rep.skipped_mach else
               "this run is steady and they are for k > 0" if rep.skipped_k else "; ".join(rep.notes) or "none applies")
        warn(f"The matrices of gaf_replace_file are not used at Mach {tab.mach:g}: {why}.", FlaapWarning)
        return tab
    text = "; ".join(f"{kind} at {len(i)} of {nk} k" for kind, i in rep.kinds.items())
    out.log(f"gaf_replace_file: Mach {tab.mach:g}: {text}; the largest entry changes by {100 * rep.change:.3g} %")
    out.summary["gaf_replaced"] = text
    out.summary["gaf_replaced_change"] = rep.change
    if any(len(i) < nk for i in rep.kinds.values()):
        warn("gaf_replace_file does not cover every reduced frequency of the run; the other values stay computed, so the "
             "tables may jump between them.", FlaapWarning)
    if keep_cp and new.cp is not None:
        warn("gaf_replace_file: pressures, box loads and the loads or stresses found from them still come from the computed "
             "aerodynamics, not from the matrices of the file.", FlaapNotice)
    return new


def _kept_table(tab):
    import copy
    kept = copy.copy(tab)
    if getattr(tab, "zona6_bodies", None) is not None:
        kept.zona6_bodies = dict(tab.zona6_bodies)
    return kept


def save_table(out, case, tab):
    from ..aero import gaf_io as G
    v = case.values
    if _auto(v, "gaf_save"):
        path = out.dir / "gaf_tables.txt"
    else:
        path = _cfg_path(case, "gaf_save")
    meta = table_metadata(case, tab)
    sets = getattr(out, "_gaf_sets", None)
    if sets is None:
        sets = out._gaf_sets = {}
    # a copy: the caller sets the gust column of an antisymmetric model to zero afterwards
    sets[round(float(tab.mach), 9)] = (_kept_table(tab), meta)
    G.save_gaf(path, [sets[m] for m in sorted(sets)])
    try:
        rel = path.resolve().relative_to(out.dir.resolve()).as_posix()
        _artifact(out, rel, "gaf", "GAF tables for gaf_file")
        side = G.pressure_file(path)
        if path.suffix.lower() != ".npz" and any(t.cp is not None for t, _m in sets.values()):
            _artifact(out, side.resolve().relative_to(out.dir.resolve()).as_posix(), "gaf",
                      "Panel pressures of the GAF tables (keep beside them)")
    except ValueError:
        pass
    out.log(f"gaf_save: {len(sets)} GAF table set(s) written to {path}")
    out.summary["gaf_save"] = str(path)


def _deck_piston(mesh) -> list:
    """Per-box data of the CAERO5 / PAERO5 cards for a table hash (nothing for other meshes: old hashes hold)."""
    out = []
    for name in ("thickness_slope_sq", "piston_tan_sweep"):
        a = getattr(mesh, name, None)
        if a is not None:
            out += [name, np.asarray(a, float)]
    for first, nc, machs, al in getattr(mesh, "piston_alpha_table", None) or []:
        out += ["piston_alpha", np.array([first, nc], float), np.asarray(machs, float), np.asarray(al, float)]
    return out


def _table_key(case, keep_cp, kv):
    from ..aero import gaf_io as G
    from .specs import AERO_KEYS
    v = case.values
    aero = {k: v[k] for k in sorted(AERO_KEYS) if k in v and k not in DB_KEYS and not k.startswith("gaf_replace")
            and not k.startswith("aic_correction") and k not in ("k_list", "kmax", "nk")}
    aero.update({k: v[k] for k in sorted(v) if k.startswith(("surface", "control", "incidence", "twist", "airfoil",
                                                             "body","zona7_fixed_cylinder"))})
    if v.get("aero_method") == "tsd":
        from .builder import tsd_alpha
        aero["tsd_alpha"] = tsd_alpha(v)
    modal = case.modal
    items = [TABLE_CACHE_VERSION, str(v.get("aero_method")), G.mesh_hash(case.mesh), G.modes_hash(case.modes),
             repr(float(case.mach)), repr(float(case.bref)), np.asarray(kv, float), bool(keep_cp),
             json.dumps(aero, sort_keys=True, default=str)]
    ys = getattr(case.mesh, "thickness_slope", None)       # section thickness (thickness_sectionN, contour files)
    if ys is not None:
        items.append(np.asarray(ys, float))
        yl = getattr(case.mesh, "thickness_le_slope", None)   # zona7 theta-dot thickness factor H (new tables)
        if yl is not None:
            items += ["thickness_rate_factor", np.asarray(yl, float)]
    items += _deck_piston(case.mesh)
    for name in ("nodes", "shapes"):
        a = getattr(modal, name, None)
        if a is not None:
            items.append(np.asarray(a, float))
    sh = _section_hash(case)                               # TSD sections: the file content, not only its name
    if sh is not None:
        items += ["tsd_section_hash", sh]
    gd = getattr(case.mesh, "gust_dir", None)              # gust_direction other than vertical (gust column)
    if gd is not None:
        items += ["gust_dir", np.asarray(gd, float)]
    gx = getattr(case.mesh, "gust_x0", None)               # gust_x0: gust reference point of the gust column
    if gx is not None:
        items += ["gust_x0", repr(float(gx))]
    f = _freq(case)
    if f is not None:
        items.append(np.asarray(f, float))
    if _corr(v):                       # corrected table (zona7): the correction keys and the target file content
        items.append(json.dumps({k: v[k] for k in sorted(v) if k.startswith("aic_correction")}, default=str))
        if _set(v, "aic_correction_file"):
            items.append(_cfg_path(case, "aic_correction_file").read_bytes())
    return G.bytes_hash(*items)


def _table_cache(out, case, keep_cp, inner):
    from ..aero.gaf import GAFTable
    from .builder import case_k_values
    v = case.values
    method = str(v.get("aero_method", "dlm"))
    if method == "dlm":
        return inner(out, case, keep_cp)          # DLM: the influence matrices are cached (dlm_aero_model)
    if method not in TABLE_CACHE_METHODS:
        out.log(f"  aero_cache: not used for aero_method {method} (only the DLM influence matrices and the GAF "
                f"tables of {', '.join(TABLE_CACHE_METHODS)} are cached)")
        return inner(out, case, keep_cp)
    kv = case_k_values(case)
    name = f"gaf_{method}_{_table_key(case, keep_cp, kv)}.npz"
    store = current() if _in_memory(v) else None
    if store is None:
        d = cache_dir(out, case)
        d.mkdir(parents=True, exist_ok=True)
        f = d / name
        found = f if f.is_file() else None
    else:
        f = Path(name)
        found = store.get("tables", name, 0)
        found = None if found is None else io.BytesIO(found)
    import zipfile
    if found is not None:
        try:
            with np.load(found, allow_pickle=False) as archive:
                z = dict(archive)
            opt = lambda n: z[n] if n in z and z[n].size else None             # noqa: E731
            tab = GAFTable(z["k"], z["Q"], opt("Qg"), float(z["mach"]), float(z["bref"]),
                           [str(n) for n in z["names"]], opt("cp"), opt("cpg"),
                           sectional=str(v.get("aero_method")) == "strip")
            from ..aero.gaf_io import validate_table
            validate_table(tab, {}, f)
            if tab.cp is not None and (tab.cp.shape != (len(kv), case.mesh.n, len(tab.names))
                                      or not np.isfinite(tab.cp).all()):
                raise ValueError("invalid cached surface pressure")
            if tab.cpg is not None and (tab.cpg.shape != (len(kv), case.mesh.n)
                                       or not np.isfinite(tab.cpg).all()):
                raise ValueError("invalid cached gust pressure")
            if keep_cp and method == "tsd" and case.values.get("tsd_panel_loads") and (
                    tab.cp is None or tab.cpg is None):
                raise ValueError("missing TSD panel loads")
            if not np.array_equal(tab.k, kv) or tab.mach != case.mach or tab.bref != case.bref or len(tab.names) != _ncols(case):
                raise ValueError("cache geometry or dimensions changed")
            facts, notes, files = (json.loads(str(z[n])) for n in ("summary", "notes", "files"))
            if str(z["cp_note"]):
                tab.cp_note = str(z["cp_note"])
            if method == "tsd" and facts.get("tsd_mean_converged") is not True and not facts.get("tsd_mean_file"):
                raise ValueError("unverified TSD mean")
            payloads = [z[a["file"]].tobytes() for a in files]
            for a, payload in zip(files, payloads):
                (out.dir / a["file"]).write_bytes(payload)
                out.file(a["file"], a["kind"], a["title"])
                if a["kind"] in KINDS and getattr(out, "kept", None) is not None:      # for the export key
                    out.kept.setdefault("data", []).append(
                        (Path(a["file"]).stem, read_result(out.dir / a["file"], a["kind"]), a["kind"], a["title"]))
            out.summary.update(facts)
            for text, notice in notes:
                warn(text, notice=notice)
            if store is not None:
                out.log(f"{method} GAF table taken from an earlier run of the study (same aerodynamics)")
                return tab
            out.log(f"aero_cache: {method} GAF table read from {f.name} (no aerodynamic solve)")
            _cache_summary(out, case.mach, {"hit": True, "file": f.name})
            return tab
        except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile) as exc:
            out.log(f"  aero_cache: invalid {f.name}, recomputing ({exc})")
    before, n_files = dict(out.summary), len(out.artifacts)
    tab, notes = _with_notes(lambda: inner(out, case, keep_cp))
    e = np.zeros(0)
    # what the table adds to results.txt, its files and its warnings: a run that reads the table says the same
    facts = {k: x for k, x in out.summary.items() if k.startswith("tsd_") or k not in before or before[k] is not x}
    files = out.artifacts[n_files:]
    native = {"summary": json.dumps(facts, default=lambda x: x.tolist()), "notes": json.dumps(notes),
              "cp_note": getattr(tab, "cp_note", None) or "", "files": json.dumps(files)}
    for a in files:
        native[a["file"]] = np.frombuffer((out.dir / a["file"]).read_bytes(), dtype=np.uint8)

    def write(fh):
        np.savez(fh, k=tab.k, Q=tab.Q, Qg=e if tab.Qg is None else tab.Qg, mach=tab.mach, bref=tab.bref,
                 names=np.array([str(n) for n in tab.names]), cp=e if tab.cp is None else tab.cp,
                 cpg=e if tab.cpg is None else tab.cpg, **native)
    if store is not None:
        fh = io.BytesIO()
        write(fh)
        store.put(f.name, 0, fh.getvalue())
        return tab
    import uuid
    tmp = f.with_suffix(f".{uuid.uuid4().hex}.tmp.npz")
    with open(tmp, "wb") as fh:
        write(fh)
    tmp.replace(f)
    out.log(f"aero_cache: {method} GAF table stored as {f.name}")
    _cache_summary(out, case.mach, {"hit": False, "file": f.name})
    return tab


def _with_notes(solve):
    """``(solve(), [[text, is a notice], ...])``: the FLAAP warnings and notices raised by ``solve``, which reach the
    recorder of the run as usual."""
    seen = []
    try:
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always", FlaapWarning)
            warnings.simplefilter("always", FlaapNotice)
            result = solve()
    finally:
        for w in seen:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return result, [[str(w.message), issubclass(w.category, FlaapNotice)] for w in seen
                    if issubclass(w.category, (FlaapWarning, FlaapNotice))]


def _cache_summary(out, mach, d):
    """``aero_cache`` entry of results.txt: the dict of the one Mach of a run, or set1, set2 ... (with mach)
    when the run builds tables at several Mach numbers (mach_list)."""
    per = getattr(out, "_aero_cache_machs", None)
    if per is None:
        per = out._aero_cache_machs = {}
    per[round(float(mach), 9)] = d
    out.summary["aero_cache"] = d if len(per) == 1 else {
        f"set{i}": {"mach": m, **per[m]} for i, m in enumerate(sorted(per), 1)}


def finish_dlm(out, am):
    """Log the AIC-cache use of a DLM table."""
    p = getattr(am, "_disk_aic", None)
    if p is not None:
        out.log(f"aero_cache: DLM influence matrices {p.hits} read, {p.misses} computed ({p.dir})")
        _cache_summary(out, am.mach, {"aic_hits": int(p.hits), "aic_misses": int(p.misses)})


# ----------------------------------------------------------------- flutter boundary versus Mach (mach_list)
def mach_case(out, case, mach):
    """The case at one ``mach_list`` entry (``flutter_ext.run_mach_list``).  ``dataclasses.replace(case,
    mach=M)`` unless automatic selection changes the method, or the zona7 control fractions vary
    with Mach (including explicit zona7). Use the method of a single-Mach run at M, with the
    aero mesh of that method (zona7 control points depend on M) and the mode shapes splined onto it by the case's
    own spline plan, so that each Mach gives what a run of the same config at that Mach gives.  The structure, the
    flat box mesh and the spline plan are built once (``build_case``); the per-Mach meshes are kept."""
    import dataclasses
    v = case.values
    mach = float(mach)
    same = dataclasses.replace(case, mach=mach)
    automatic = case.extra.get("aero_method_auto", False)
    am0 = str(v.get("aero_method"))
    if case.mesh is None or "aero_mesh_flat" not in case.extra:
        return same
    if not automatic:
        if am0 != "zona7":
            return same
        if not mach > 1.:
            raise ValueError("explicit zona7 needs supersonic Mach numbers throughout the sweep")
        from ..aero.supersonic_panel import control_fractions
        if (str(v.get("zona7_control", "auto")).lower() != "auto"
                or np.array_equal(case.mesh.panel_control, control_fractions(case.mesh, mach))):
            return same
        want = "zona7"
    else:
        from .auto_aero import auto_method_for_mach
        want = auto_method_for_mach(mach)
        if want != "dlm" and case.mesh.ground_z is not None:
            raise ValueError("ground_height needs the subsonic doublet lattice (Mach below 1)")
    bodies = "zona6" in case.extra
    if bodies and want == "dlm":
        want = "zona6"
    if am0 not in ("dlm", "sonic", "zona7", "zona6"):
        return same
    if want == am0 and (want in ("dlm", "zona6") or abs(mach - float(case.mach)) <= 1e-12):
        return same
    store = case.extra.setdefault("_mach_cases", {})
    key = round(mach, 9)
    if key in store:
        return store[key]
    if case.controls or "hinge" in case.extra or bodies:
        # The hinge matrices and control columns depend on the new panel locations as well; with bodies the
        # carry-through boxes differ below and above Mach 1.
        from .builder import build_case
        from .flutter_ext import select_modes
        vM = dict(v, mach=mach, aero_method="auto" if automatic else want)
        for k in getattr(case.extra.get("aero_deck"), "body_keys", ()):        # the deck gives its bodies again
            vM.pop(k, None)
        log = out.log if out is not None else print
        updated = build_case(vM, case.extra["config_dir"], with_controls=bool(case.controls), log=log)
        selected, _, _ = select_modes(updated, vM, log)
        store[key] = selected
        case.extra.setdefault("_mach_methods", {})[key] = want
        return selected
    from .builder import elastic_aero_modes, section_thickness_mesh, zona7_mesh
    vM = dict(v)
    vM["aero_method"], vM["mach"] = want, mach
    log = (lambda s: out.log(s)) if out is not None else print
    mesh = zona7_mesh(case.extra["aero_mesh_flat"], vM, log)
    mesh = section_thickness_mesh(mesh, vM, case.extra.get("config_dir"), log, case.extra.get("aero_deck"))
    modes = elastic_aero_modes(case.extra["spline_plan"], mesh, case.modal, vM, list(case.names), case.extra, log)
    cM = dataclasses.replace(case, values=vM, mesh=mesh, modes=modes, mach=mach)
    store[key] = cM
    case.extra.setdefault("_mach_methods", {})[key] = want
    log(f"mach_list: M = {mach:g} -> aero_method {want}, aero mesh and mode shapes for this Mach")
    return cM


def fsi_values(v):
    """(b, omega_alpha, mass per volume) of the flutter speed index, or None without fsi_omega_alpha."""
    if v.get("fsi_omega_alpha") is None:
        return None
    return (float(v["fsi_b"]) if v.get("fsi_b") is not None else None, float(v["fsi_omega_alpha"]),
            float(v["fsi_mass_density"]))


def boundary_columns(out, v, case, rows):
    """Columns added to the boundary-versus-Mach rows (``run_mach_list``): ``aero_method`` when aero_method auto
    switched method between the Mach numbers, and with ``fsi_omega_alpha`` / ``fsi_mass_density`` the flutter
    speed index FSI = V_f / (b omega_alpha sqrt(mu)), mu = fsi_mass_density / rho (rho = density of the
    boundary; matched_FSI with the matched density), b = fsi_b (default bref), and f_f / f_alpha =
    2 pi f_f / omega_alpha (definition as flaap.models.agard445.flutter_speed_index, Yates 1987)."""
    meths = case.extra.get("_mach_methods")
    fsi = fsi_values(v)
    for rs in rows.values():
        for rw in rs:
            if meths:
                rw["aero_method"] = meths.get(round(float(rw["mach"]), 9), str(case.values.get("aero_method")))
            if fsi is None:
                continue
            b = fsi[0] if fsi[0] is not None else float(case.bref)
            om, md = fsi[1], fsi[2]

            def index(V, rho):
                return V / (b * om * np.sqrt(md / rho)) if np.isfinite(V) and rho > 0 else np.nan
            rw["mass_ratio"] = md / rw["density"]
            rw["FSI"] = index(rw["V_f"], rw["density"])
            rw["freq_ratio"] = 2 * np.pi * rw["f_f"] / om
            rw["matched_FSI"] = index(rw["matched_V"], rw["matched_density"]) \
                if np.isfinite(rw["matched_density"]) else np.nan
    if fsi is None:
        return
    for m, rs in rows.items():
        for rw in rs:
            out.log(f"  M = {rw['mach']:g} ({m}): FSI = {rw['FSI']:.4f}, omega_f / omega_alpha = "
                    f"{rw['freq_ratio']:.4f}, mu = {rw['mass_ratio']:.2f}"
                    + (f", aero_method {rw['aero_method']}" if "aero_method" in rw else ""))
        plt = _plt()
        x = [rw["mach"] for rw in rs]
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        ax[0].plot(x, [rw["FSI"] for rw in rs], "o-", label="at the given density")
        ax[0].plot(x, [rw["matched_FSI"] for rw in rs], "s--", label="matched point")
        ax[0].set_ylabel("flutter speed index V_f / (b omega_alpha sqrt(mu))")
        ax[0].legend(fontsize=7)
        ax[1].plot(x, [rw["freq_ratio"] for rw in rs], "o-")
        ax[1].set_ylabel("omega_f / omega_alpha")
        for a in ax:
            a.set_xlabel("Mach")
            a.grid(alpha=0.3)
            if any(rw["mach"] < 1 for rw in rs) and any(rw["mach"] > 1 for rw in rs):
                a.axvline(1.0, color="0.6", lw=0.8)
        fig.suptitle(f"flutter speed index versus Mach ({m})")
        fig.tight_layout()
        out.savefig(fig, f"curves_machlist_{m}_fsi.png", f"flutter speed index versus Mach ({m})")


def fsi_curves(rs):
    """Extra columns of curves_machlist_<method>.txt (empty without the fsi_* keys)."""
    if not rs or "FSI" not in rs[0]:
        return {}
    return {"FSI": [rw["FSI"] for rw in rs], "freq_ratio": [rw["freq_ratio"] for rw in rs],
            "matched_FSI": [rw["matched_FSI"] for rw in rs]}


def _plt():
    from . import runner as R
    return R._plt()
