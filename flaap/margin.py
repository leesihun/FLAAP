"""Headless flutter / divergence margin over a flight envelope (no file output).

For design loops that evaluate many structural variants of one configuration (same structural node set, same
aero planform, new stiffness / mass):

    from flaap.margin import FlutterMarginAnalyzer
    an = FlutterMarginAnalyzer.from_config("config_flutter.txt")        # structure + aero mesh + spline, once
    env = [(0.0, 0.30, 60.0), (3000.0, 0.40, 70.0)]                     # (altitude m, Mach, EAS m/s) corners
    r = an.evaluate(env)                                                # modal model of the config
    r = an.evaluate(env, modal=read_calculix_modal("wb_s50.frd", deck="wb_s50.inp", nmodes=6))   # new design

What is reused between calls (``FlutterMarginAnalyzer.cache_info()``):

* the spline operators (:func:`flaap.structures.spline.spline_cache`, keyed by mesh + node coordinates): a new
  modal model on the same nodes only multiplies its shapes by the cached matrices;
* the DLM influence matrices, LU-factorised per (Mach, k): a new design costs one back-substitution per k
  with the mode columns as right-hand sides, no new AIC;
* the GAF tables per (mode shapes, Mach).

Per envelope point (altitude h, Mach M, EAS V_E): density rho(h) from the ISA, GAFs at M, a PK sweep in true
airspeed up to ``vmax_factor * factor * V_E * sqrt(rho0 / rho)``, the first instability (``FlutterResult.critical``)
converted to EAS, and static divergence from Re Q(k = 0) at M (q_D, so V_D,EAS = sqrt(2 q_D / rho0) is
altitude independent).  Margins are ``V_EAS / (factor * V_E) - 1`` (>= 0: no instability up to factor x the
envelope speed, CS/FAR 25.629 with factor 1.15).  When no instability is found in the sweep, the speed is None
and the margin is the lower bound ``vmax_factor - 1`` (flag ``*_found = False``).

The low end of the sweep (``vmin_fraction``) has large k = omega b / V; a branch that is beyond the GAF table there,
turns unstable on the extrapolated GAFs and is still unstable where it enters the table is not a flutter point
(``flutter.identify`` drops it), so the margin may be too high.  Such a point carries ``unstable_entry`` (mode,
``V_entry_eas`` / ``V_entry_tas``, ``k_entry``, ``f_entry_hz``, ``g_entry``, ``V_onset_extrapolated_eas``,
``k_onset_extrapolated``, ``kmax``, ``modes``, ``note``; None otherwise) and the result lists them in
``unstable_entry_points`` (indices into ``per_point``): raise kmax or ``vmin_fraction``.  No number is changed.

Mach and EAS are taken as given: the aerodynamics use M, the PK sweep uses rho(h) (non-matched analysis at
fixed Mach, as in the usual envelope check).  ``mach_of_eas`` in each point gives the Mach that V_E actually
corresponds to at h, so an inconsistent corner can be spotted.
"""
from __future__ import annotations

import hashlib
import math
import time
from pathlib import Path

import numpy as np

from .atmosphere import isa, using
from .errors import InputError

RHO0 = 1.225          # sea-level ISA density for EAS [kg/m^3]


def _digest(*arrays) -> str:
    h = hashlib.sha1()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str((a.dtype, a.shape)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def config_values(config, base=None, defaults=None, **overrides):
    """Resolved config values from a config file (path) or a dict of values, as the launcher resolves them.

    ``base``: folder for relative paths of a dict config (a file's own folder otherwise); ``defaults``: values
    a dict config gets unless it sets them (e.g. ``model`` / ``mode``); ``overrides`` replace config values.  The
    keys of a parameter study are left out: the values are those of the case itself.
    Raises ``ValueError`` on config errors.  Returns ``(values, base)``."""
    from .launcher.diagnostics import Severity
    from .launcher.parser import format_value, parse_text
    from .launcher.specs import resolve
    from .launcher.study_spec import is_study, without_study
    if isinstance(config, dict):
        raw = {**(defaults or {}), **config}
        base = Path(base or ".")
        p = base / "config_headless.txt"
        text = "\n".join(f"{k} {format_value(val)}" for k, val in raw.items())
    else:
        p = Path(config)
        text = p.read_text(encoding="utf-8")
        base = p.parent
    pc = parse_text(text, p)
    pc.values.update(overrides)
    v, rep = resolve(without_study(pc) if is_study(pc.values) else pc)
    errs = [d for d in rep.diagnostics if d.severity is Severity.ERROR]
    if errs:
        raise ValueError("config errors: " + "; ".join(f"{d.code} {d.message}" for d in errs))
    return v, base


def envelope_points(envelope) -> list[dict]:
    """Normalise an envelope: a list of ``(altitude, mach, eas)`` tuples or of dicts with keys
    ``altitude`` (m), ``mach`` and ``eas`` (m/s; ``veas`` / ``V_eas`` also accepted)."""
    pts = []
    for p in envelope:
        if isinstance(p, dict):
            q = {k.lower(): v for k, v in p.items()}
            h = float(q.get("altitude", q.get("h", 0.0)))
            m = float(q["mach"])
            e = float(q.get("eas", q.get("veas", q.get("v_eas"))))
        else:
            h, m, e = (float(x) for x in p)
        if not (e > 0 and m >= 0 and math.isfinite(h)):
            raise ValueError(f"invalid envelope point (altitude {h}, mach {m}, eas {e})")
        pts.append({"altitude": h, "mach": m, "eas": e})
    if not pts:
        raise ValueError("empty envelope")
    return pts


class FlutterMarginAnalyzer:
    """Flutter / divergence margins of modal models on one aero mesh; see the module docstring.

    ``case``: a :class:`flaap.launcher.builder.Case` (``build_case``) of a flutter configuration.  ``kvals``:
    reduced frequencies of the GAF tables (default: the config's ``k_list`` / ``kmax``, ``nk``); the divergence
    check always uses Q(k = 0) (:meth:`q0`), computed separately when the list has no 0.  ``log``: callable for the per-case timing lines (None: silent).
    """

    def __init__(self, case, kvals=None, log=print, cache_aic: bool = True):
        from .launcher.builder import k_values
        v = case.values
        am = v.get("aero_method", "dlm")
        if am not in ("dlm", "auto"):
            raise ValueError(f"FlutterMarginAnalyzer supports aero_method dlm (subsonic DLM); got {am!r}")
        if "zona6" in case.extra or any(str(k).startswith("body") and str(k)[4:].isdigit() for k in v):
            raise ValueError("FlutterMarginAnalyzer / NodalLoadAnalyzer use the plain DLM: the bodies of this "
                             "config (bodyN / body plates, aero_method zona6) are not supported and would be left "
                             "out; remove them for a wing-only margin or run the flutter / trim route")
        given = sorted(k for k in v if str(k).startswith("aero_derivative") and str(k)[15:].isdigit())
        if given:
            raise ValueError(f"FlutterMarginAnalyzer / NodalLoadAnalyzer do not apply given stability derivatives ({given[0]} ...); "
                             "remove them or run the flutter / trim route")
        if case.controls or case.extra.get("hinge_MKC") is not None:
            raise ValueError("FlutterMarginAnalyzer works on the elastic modes only (no controls / hinge_dof)")
        if "spline_plan" not in case.extra:
            raise ValueError("this structure has no re-usable spline (demo / legacy aero); give a modal-file "
                             "structure (calculix, nastran, ansys, ...), plate, goland or gmsh")
        self.case = case
        self.mesh = case.mesh
        self.bref = float(case.bref)
        self.kvals = np.asarray(k_values(v) if kvals is None else kvals, float)
        self.log = log or (lambda *_: None)
        self.cache_aic = cache_aic
        from .launcher.aero_db import headless_correction
        self._aic_corr = headless_correction(case, log=self.log)   # aic_correction of the config (None: plain DLM)
        self._spline_store: dict = {}
        self._lu: dict = {}          # (mach, k) -> lu_factor of D
        self._dlm: dict = {}         # mach -> DLM
        self._gaf: dict = {}         # (modes digest, mach) -> GAFTable
        self._q0: dict = {}          # (modes digest, mach) -> Q(k = 0) for the divergence check
        self._modes: dict = {}       # modal digest -> AeroModes
        self.timing_total = {"build_case": float(case.extra.get("_margin_build_s", 0.0))}
        # the case's own aero modes go in the cache (same spline the builder used, primed below)
        self._modes[self._modal_key(case.modal)] = case.modes
        self._prime_spline()

    # --------------------------------------------------------------- set up
    @classmethod
    def from_config(cls, config, base=None, log=print, **overrides):
        """Build from a flutter config file (path) or a dict of config values (``base``: folder for relative
        paths).  ``overrides`` replace config values (e.g. ``nmodes=8``, ``kmax=1.5``)."""
        from .launcher.builder import build_case
        t0 = time.perf_counter()
        v, base = config_values(config, base, {"model": "flutter", "mode": "pk"}, **overrides)
        quiet = (lambda *_: None)
        case = build_case(v, base, log=quiet)
        case.extra["_margin_build_s"] = time.perf_counter() - t0
        an = cls(case, log=log)
        an.log(f"margin: case built in {case.extra['_margin_build_s']:.2f} s "
               f"({case.mesh.n} boxes, {case.M.shape[0]} modes, {getattr(case.modal, 'nodes', np.zeros((0,))).shape[0]} "
               f"nodes, k = {an.kvals.size} values)")
        return an

    def _prime_spline(self):
        """Run the case's spline once inside the cache so that new modal models on the same nodes reuse it."""
        from .launcher.builder import elastic_aero_modes
        from .structures.spline import spline_cache
        t0 = time.perf_counter()
        with spline_cache(self._spline_store):
            elastic_aero_modes(self.case.extra["spline_plan"], self.mesh, self.case.modal, self.case.values,
                               list(self.case.names), self.case.extra, log=lambda *_: None)
        self.timing_total["spline"] = time.perf_counter() - t0

    @staticmethod
    def _modal_key(modal) -> str:
        return _digest(modal.nodes, modal.shapes, np.asarray(modal.M), np.asarray(modal.K))

    def _prepare_modal(self, modal, nmodes=None):
        from .launcher.builder import _select_parity
        if modal is None:
            return self.case.modal
        if nmodes is not None and modal.nmodes > nmodes:
            modal = modal.select(range(nmodes))
        return _select_parity(modal, self.case.values, self.case.extra, lambda *_: None)

    def aero_modes(self, modal):
        """Mode shapes of ``modal`` on the aero mesh (cached spline)."""
        from .launcher.builder import elastic_aero_modes
        from .structures.spline import spline_cache
        key = self._modal_key(modal)
        if key not in self._modes:
            names = list(getattr(modal, "names", None) or modal.labels or
                         [f"mode {i + 1}" for i in range(modal.M.shape[0])])
            with spline_cache(self._spline_store):
                self._modes[key] = elastic_aero_modes(self.case.extra["spline_plan"], self.mesh, modal,
                                                      self.case.values, names, self.case.extra,
                                                      log=lambda *_: None)
        return self._modes[key]

    def _lu_at(self, mach: float, k: float):
        from scipy.linalg import lu_factor
        from .aero.dlm import DLM
        key = (round(float(mach), 6), float(k))
        lu = self._lu.get(key)
        if lu is None:
            dlm = self._dlm.get(key[0])
            if dlm is None:
                dlm = self._dlm[key[0]] = DLM(self.mesh, float(mach))
            D = dlm.aic(float(k), self.bref)
            if self._aic_corr is not None:
                D = self._aic_corr(D, mach, float(k), dlm)
            dlm.clear_cache()
            lu = lu_factor(D)
            if self.cache_aic:
                self._lu[key] = lu
        return lu

    def gaf_table(self, modes, mach: float):
        """DLM GAF table of ``modes`` (AeroModes) at ``mach`` from the cached LU factors."""
        from scipy.linalg import lu_solve
        from .aero.dlm import still_plane_boxes
        from .aero.gaf import GAFTable
        key = (_digest(modes.h_c, modes.hx_c, modes.h_f), round(float(mach), 6))
        tab = self._gaf.get(key)
        if tab is not None:
            return tab
        nm, b = modes.nm, self.bref
        Q = np.zeros((self.kvals.size, nm, nm), complex)
        HA = modes.h_f * self.mesh.area[:, None]
        for i, k in enumerate(self.kvals):
            W = still_plane_boxes(modes.hx_c + 1j * (k / b) * modes.h_c, self.mesh)
            Q[i] = HA.T @ lu_solve(self._lu_at(mach, k), W)
        tab = GAFTable(self.kvals.copy(), Q, None, float(mach), b, list(modes.names))
        self._gaf[key] = tab
        return tab

    def q0(self, modes, mach: float) -> np.ndarray:
        """Steady GAF matrix Q(k = 0) of ``modes`` at ``mach`` for the divergence check, whatever the k list:
        the k = 0 entry of the GAF table when the list has it, else one more back-substitution with the
        (cached) k = 0 LU factors."""
        from scipy.linalg import lu_solve
        key = (_digest(modes.h_c, modes.hx_c, modes.h_f), round(float(mach), 6))
        Q = self._q0.get(key)
        if Q is None:
            i0 = np.flatnonzero(np.abs(self.kvals) <= 1e-12)
            if i0.size:
                Q = self.gaf_table(modes, mach).Q[int(i0[0])]
            else:
                HA = modes.h_f * self.mesh.area[:, None]
                Q = HA.T @ lu_solve(self._lu_at(mach, 0.0), modes.hx_c.astype(complex))
            self._q0[key] = Q
        return Q

    def cache_info(self) -> dict:
        n = self.mesh.n
        return {"splines": len(self._spline_store), "lu_factors": len(self._lu),
                "lu_MB": round(len(self._lu) * n * n * 16 / 2 ** 20, 1), "gaf_tables": len(self._gaf),
                "mode_sets": len(self._modes), "boxes": int(n)}

    def clear_cache(self, keep_aic: bool = True):
        """Drop cached GAF tables / mode sets (and the LU factors unless ``keep_aic``)."""
        self._gaf.clear()
        self._q0.clear()
        self._modes = {self._modal_key(self.case.modal): self.case.modes}
        if not keep_aic:
            self._lu.clear()

    # ------------------------------------------------------------- evaluate
    def evaluate(self, envelope, modal=None, *, nmodes=None, factor: float = 1.15, vmax_factor: float = 1.5,
                 npts: int = 60, vmin_fraction: float = 0.05, damping=None, label: str | None = None) -> dict:
        """Flutter / divergence margins of ``modal`` (default: the config's modal model) over ``envelope``.

        ``envelope``: ``(altitude m, Mach, EAS m/s)`` tuples or dicts (:func:`envelope_points`).  ``nmodes``:
        keep the first n modes of ``modal``.  ``factor``: required speed margin (1.15).  ``vmax_factor``: PK
        sweep to ``vmax_factor * factor * EAS`` (in TAS at each altitude), ``npts`` speeds from
        ``vmin_fraction`` of that.  ``damping``: modal damping ratio for a new ``modal`` without one.

        Returns a dict (JSON-serialisable: floats, None, bools, lists) -- see the module docstring.
        """
        from .flutter import identify, pk_method, unstable_entries, unstable_entry_note
        from .trim import divergence
        t_all = time.perf_counter()
        tm = {"modes": 0.0, "gaf": 0.0, "pk": 0.0, "divergence": 0.0}
        pts = envelope_points(envelope)
        t0 = time.perf_counter()
        mm = self._prepare_modal(modal, nmodes)
        if damping is not None:
            mm = mm.select(range(mm.nmodes))                  # a copy: the caller's model is not changed
            mm.damping = np.broadcast_to(np.asarray(damping, float), (mm.nmodes,)).copy()
        modes = self.aero_modes(mm)
        tm["modes"] = time.perf_counter() - t0
        M = np.asarray(mm.M, float)
        K = np.asarray(mm.K, float)
        Cm = mm.C() if callable(getattr(mm, "C", None)) else getattr(mm, "C", None)
        C = np.zeros_like(M) if Cm is None else np.asarray(Cm, float)
        n = M.shape[0]
        div_cache: dict = {}
        out_pts = []
        for p in pts:
            h, mach, eas = p["altitude"], p["mach"], p["eas"]
            with using(getattr(self.case, "extra", {}).get("atmosphere")):
                atm = isa(h)
            rho, a = float(atm.density), float(atm.speed_of_sound)
            sig = math.sqrt(rho / RHO0)
            t0 = time.perf_counter()
            tab = self.gaf_table(modes, mach)
            tm["gaf"] += time.perf_counter() - t0
            # static divergence at this Mach (altitude independent in EAS)
            t0 = time.perf_counter()
            mk = round(mach, 6)
            if mk not in div_cache:
                try:                    # Q(k = 0) is computed even when k_list has no 0
                    qd = divergence(K, np.real(self.q0(modes, mach)[:n, :n]))
                except (np.linalg.LinAlgError, InputError):      # a mode without stiffness
                    qd = None
                div_cache[mk] = qd
            qd = div_cache[mk]
            tm["divergence"] += time.perf_counter() - t0
            vd_eas = math.sqrt(2.0 * qd / RHO0) if qd else None
            # PK sweep in TAS at rho(h)
            vreq = factor * eas
            vhi = vmax_factor * vreq / sig
            V = np.linspace(vmin_fraction * vhi, vhi, int(npts))
            t0 = time.perf_counter()
            res = pk_method(M, K, tab, rho, V, C=C)
            identify(res)
            tm["pk"] += time.perf_counter() - t0
            crit = res.critical()
            vf_eas = None if crit is None else float(crit.velocity) * sig
            kind = None if crit is None else crit.kind
            lb = vmax_factor - 1.0
            fl_margin = (vf_eas / vreq - 1.0) if vf_eas is not None else lb
            dv_margin = (vd_eas / vreq - 1.0) if vd_eas is not None else None
            unconv = int(np.count_nonzero(~res.converged)) if res.converged is not None else 0
            # a branch already unstable where it enters the GAF table, its onset on extrapolated GAFs below the
            # answer: the margin above may be too high (it is not changed; raise kmax or vmin_fraction)
            ue = unstable_entries(res)
            ue = None if not ue else {
                "mode": int(ue[0]["branch"]) + 1, "name": ue[0]["name"],
                "V_entry_eas": float(ue[0]["entry_velocity"]) * sig, "V_entry_tas": float(ue[0]["entry_velocity"]),
                "k_entry": float(ue[0]["entry_k"]), "f_entry_hz": float(ue[0]["entry_freq_hz"]),
                "g_entry": float(ue[0]["entry_g"]),
                "V_onset_extrapolated_eas": float(ue[0]["onset_velocity_extrapolated"]) * sig,
                "k_onset_extrapolated": float(ue[0]["onset_k_extrapolated"]), "kmax": float(ue[0]["kmax"]),
                "modes": [int(x["branch"]) + 1 for x in ue], "note": unstable_entry_note(res, ue[0]),
                # False: its PK root did not converge where it enters the table (k / f / g_entry NaN)
                "entry_converged": ue[0].get("entry_converged", True)}
            out_pts.append({
                "altitude": h, "mach": mach, "eas": eas, "density": rho, "tas": eas / sig,
                "mach_of_eas": eas / sig / a, "required_eas": vreq, "sweep_tas_max": float(vhi),
                "flutter_found": vf_eas is not None, "flutter_kind": kind,
                "V_flutter_eas": vf_eas, "V_flutter_tas": None if crit is None else float(crit.velocity),
                "f_flutter_hz": None if crit is None else float(crit.freq_hz),
                "k_flutter": None if crit is None else float(crit.k),
                "flutter_mode": None if crit is None else int(crit.branch) + 1,
                "flutter_margin": fl_margin,
                "divergence_found": vd_eas is not None, "q_divergence": qd, "V_divergence_eas": vd_eas,
                "divergence_margin": dv_margin,
                "compliant": (fl_margin >= 0.0) and (dv_margin is None or dv_margin >= 0.0),
                "pk_unconverged": unconv,
                "unstable_entry": ue,
                "points": [{"kind": q.kind, "mode": q.branch + 1, "V_eas": float(q.velocity) * sig,
                            "f_hz": float(q.freq_hz)} for q in sorted(res.points, key=lambda q: q.velocity)],
            })
        # governing values
        fl = [q for q in out_pts if q["flutter_found"]]
        dv = [q for q in out_pts if q["divergence_found"]]
        gov = min(out_pts, key=lambda q: min(q["flutter_margin"],
                                             q["divergence_margin"] if q["divergence_margin"] is not None
                                             else np.inf))
        fgov = min(out_pts, key=lambda q: q["flutter_margin"])
        min_fl = fgov["flutter_margin"]
        dvm = [q["divergence_margin"] for q in out_pts if q["divergence_margin"] is not None]
        tm["total"] = time.perf_counter() - t_all
        result = {
            "label": label,
            "V_flutter_eas": min((q["V_flutter_eas"] for q in fl), default=None),
            "f_flutter_hz": (min(fl, key=lambda q: q["V_flutter_eas"])["f_flutter_hz"] if fl else None),
            "V_divergence_eas": min((q["V_divergence_eas"] for q in dv), default=None),
            "flutter_margin": min_fl,
            "flutter_margin_is_bound": not fgov["flutter_found"],
            "divergence_margin": min(dvm) if dvm else None,
            "margin": min([min_fl] + dvm),
            "compliant": all(q["compliant"] for q in out_pts),
            # envelope points with a branch already unstable where it enters the GAF table (per_point[i].unstable_entry):
            # their flutter result may miss a lower instability, so ``compliant`` is not proven there
            "unstable_entry_points": [i for i, q in enumerate(out_pts) if q["unstable_entry"]],
            "governing_point": {k: gov[k] for k in ("altitude", "mach", "eas")},
            "factor": factor, "vmax_factor": vmax_factor,
            "nmodes": n, "freq_hz": [float(f) for f in mm.freq_hz],
            "per_point": out_pts,
            "timing": {k: round(val, 4) for k, val in tm.items()},
            "cache": self.cache_info(),
        }
        self.log(f"margin{' ' + label if label else ''}: {len(pts)} point(s), {n} modes -> flutter margin "
                 f"{min_fl:+.3f}{' (bound)' if result['flutter_margin_is_bound'] else ''}, divergence margin "
                 f"{'none' if not dvm else f'{min(dvm):+.3f}'}, compliant {result['compliant']}  | "
                 + ", ".join(f"{k} {val:.3f} s" for k, val in tm.items()))
        for i in result["unstable_entry_points"]:
            self.log(f"margin: point {i + 1}: " + out_pts[i]["unstable_entry"]["note"])
        return result


def flutter_margin(config, envelope, modal=None, **kw) -> dict:
    """One-shot: :meth:`FlutterMarginAnalyzer.from_config(config).evaluate(envelope, modal, **kw)`.  For many
    designs keep the analyzer so the spline, AIC and GAF caches are reused."""
    an = FlutterMarginAnalyzer.from_config(config, log=kw.pop("log", print))
    return an.evaluate(envelope, modal, **kw)
