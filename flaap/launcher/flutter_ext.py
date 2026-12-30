"""Flutter route with the flutter-parameter options (keys in :mod:`flaap.launcher.flutter_spec`, numerics in
:mod:`flaap.flutter_param`).

:func:`flaap.launcher.runner.route_flutter` hands a config over to :func:`route_flutter_ext` when any of these
keys is set (:func:`wants_ext`); without them the unchanged route runs.  ZAERO counterparts:

=====================  =======================================================================================
FIXMATM                ``sweep altitude``: fixed Mach, matched altitude (``V = M a(h)``, ``rho(h)``), one GAF table
FIXMACH / FIXMDEN      ``sweep pairs``: speed with density (or altitude) pairs at the fixed Mach
FIXHATM                ``sweep mach``: fixed altitude, one GAF table per Mach, matched Mach where ``V_f = M a(h)``
(boundary vs Mach)     ``mach_list``: ``V_f``, ``f_f``, ``q_f`` per Mach at a density and the matched altitude
TABDMP1                ``damping_table`` / ``mode_damping`` with ``damping_type`` g | zeta
MLIST                  ``modes_select`` / ``modes_omit``
assumed damping        ``damping_levels``: read-off of the ``g = g_s`` crossings (``curves_readoff_<m>.txt``)
FLTPRAM                ``variationN``: boundary versus a structural / density parameter (``curves_variation_<m>``)
sensitivities          ``sensitivity true``: analytic ``dV_f/dp``, ``df_f/dp`` (``sensitivity_<m>.txt``)
=====================  =======================================================================================

Every result keeps the output contract: ``flutter_<m>.txt`` (with the flight-path columns of each point and a
``path`` table), ``curves_*.txt``, ``sensitivity_<m>.txt`` and figures.
"""
from __future__ import annotations

import dataclasses
import math
import time

import numpy as np

from .. import flutter_param as FP
from ..atmosphere import altitude_from_density, isa, limits
from ..flutter import flutter_margin_check, identify, matched_point
from . import runner as R
from . import words_spec as W
from .builder import build_case, velocity_range
from .flutter_asym_spec import mass_keys
from .flutter_spec import DEFAULT_LEVELS, FLUTTER_PARAM_KEYS, _lst, variation_keys, variation_tokens

RIGID_TOL = 1e-3          # f_i < RIGID_TOL * f_max: rigid-body mode
ACCEPT_V = 0.05           # Newton boundary accepted when within 5 % (speed) of the sweep crossing


# ----------------------------------------------------------------------------------------------------------
def wants_ext(v: dict) -> bool:
    """True when the config uses any flutter-parameter option (else the unchanged flutter route runs)."""
    if v.get("mode") not in ("pk", "k", "p", "g", "all"):
        return False
    if variation_keys(v) or mass_keys(v):
        return True
    for k in FLUTTER_PARAM_KEYS:
        if k == "sweep":
            if str(v.get("sweep", "speed")).lower() != "speed":
                return True
        elif k in v and v[k] is not None:
            return True
    return False


def _floats(x) -> list[float]:
    return [float(t) for t in _lst(x)]


def _dT(v) -> float:
    return float(v.get("isa_delta_temp", 0.0) or 0.0)


def _speed_density(v) -> tuple[float, float | None]:
    """(density, altitude or None) of a constant-density speed sweep (``density`` or ISA at ``altitude``)."""
    if "density" in v:
        return float(v["density"]), None
    h = float(v.get("altitude", 0.0))
    return isa(h, _dT(v)).density, h


def _methods(v) -> list[str]:
    if v["mode"] != "all":
        return [v["mode"]]
    m = v.get("methods", ["pk"])
    return [m] if isinstance(m, str) else [str(x) for x in m]


# ----------------------------------------------------------------------------------------------------------
# mode selection
# ----------------------------------------------------------------------------------------------------------
def select_modes(case, v, log):
    """Case restricted to the selected structural modes (M, K, C, hinge coupling, aero mode columns, zona6 body
    modes, names, mode files).  Hinge DOFs (``hinge_dof``) and control columns are always kept.  Returns
    (case, 1-based numbers of the modes in use, number of structural modes before the selection)."""
    modal = case.modal
    sel, omit = v.get("modes_select"), v.get("modes_omit")
    if "modes_in_use" in case.extra:                        # build_case did it (gust, transient, ase, maneuver)
        return case, *case.extra["modes_in_use"]
    coupled = not hasattr(modal, "nmodes")                  # body axes / free aircraft: full M, K, C
    if coupled and (not hasattr(modal, "select") or (sel is None and omit is None)):
        n = np.asarray(case.M).shape[0]
        if sel is not None or omit is not None:
            from ..errors import InputError
            k = "modes_select" if sel is not None else "modes_omit"
            raise InputError(f"{W.label(k)}: structure {v.get('structure')} has no modes to choose from.", field_name=k,
                             hint=f"Remove {k}")
        return case, list(range(1, n + 1)), n
    ns = modal.ns if coupled else modal.nmodes
    f = (np.sqrt(np.abs(np.diag(modal.K) / np.diag(modal.M))) / (2 * np.pi) if coupled
         else np.asarray(modal.freq_hz, float))
    if sel is None and omit is None:
        log("modes in use: all " + ", ".join(f"{i + 1} ({f[i]:.4g} Hz)" for i in range(ns)))
        return case, list(range(1, ns + 1)), ns
    try:
        idx = FP.mode_indices(ns, [int(float(x)) for x in _lst(sel)] if sel is not None else None,
                              [int(float(x)) for x in _lst(omit)] if omit is not None else None)
    except ValueError as e:
        from ..errors import InputError
        k = "modes_select" if sel is not None else "modes_omit"
        raise InputError(f"{W.label(k)}: {e}.", field_name=k, hint=W.KEY_SYNTAX.get(k)) from None
    rigid = [i for i in range(ns) if f[i] <= RIGID_TOL * max(float(f.max()), 1e-12)]
    if not rigid and coupled:
        rigid = list(range(int(modal.n_rigid)))
    dropped_rigid = [i + 1 for i in rigid if i not in idx]
    if dropped_rigid:
        log(f"  warning: rigid-body mode(s) {dropped_rigid} left out: the aircraft is then restrained in those "
            "motions (body-freedom / short-period coupling is lost); keep them for a free-flying aircraft")
    ntot = case.modes.nm if case.modes is not None else ns
    cols = list(idx) + list(range(ns, ntot))                 # hinge DOF and control columns follow the modes
    names = [case.names[i] for i in idx] + list(case.names[ns:])
    ex = dict(case.extra)
    if "hinge_MKC" in ex:
        nh = np.asarray(ex["hinge_MKC"][0]).shape[0]
        keep = list(idx) + list(range(ns, nh))
        ex["hinge_MKC"] = tuple(np.asarray(A, float)[np.ix_(keep, keep)] for A in ex["hinge_MKC"])
        if nh > ns:
            log(f"  hinge DOF(s) kept: {', '.join(case.names[ns:nh])}")
    if "zona6" in ex:
        from ..aero.zona6 import BodyModes
        z = dict(ex["zona6"])
        bm = z["body_modes"]
        bc = [c for c in cols if c < bm.d.shape[2]]
        z["body_modes"] = BodyModes(bm.d[:, :, bc], bm.dx[:, :, bc])
        ex["zona6"] = z
    for k in ("force_transfer", "flutter_C", "flutter_Kh"):
        ex.pop(k, None)
    if case.controls:
        log(f"  control column(s) kept: {', '.join(case.controls)}")
    new = dataclasses.replace(case, modal=modal.select(idx),
                              modes=case.modes.select(cols) if case.modes is not None else None, names=names, extra=ex)
    log("modes in use: " + ", ".join(f"{i + 1} ({f[i]:.4g} Hz)" for i in idx)
        + f"  ({len(idx)} of {ns}; left out: {', '.join(str(i + 1) for i in range(ns) if i not in idx) or 'none'})")
    return new, [i + 1 for i in idx], ns


# ----------------------------------------------------------------------------------------------------------
# structural damping
# ----------------------------------------------------------------------------------------------------------
def structure(case, v, nums, n_all, log) -> FP.Structure:
    """Structure of the case with the damping of ``mode_damping`` / ``damping_table`` (type ``damping_type``), or
    the scalar ``damping`` (viscous zeta, carried per mode; the K method leaves it out as before)."""
    M = np.array(case.M, float)
    K = np.array(case.K, float)
    C = np.array(case.C(), float)
    modal = case.modal
    if not hasattr(modal, "nmodes"):
        if "mode_damping" in v or "damping_table" in v:
            raise ValueError("mode_damping / damping_table need a modal structure (per-mode frequencies)")
        return FP.Structure(M, K, C, M.shape[0], "viscous", np.zeros(M.shape[0]), scalar=True)
    ns = modal.nmodes
    zeta = np.asarray(modal.damping, float)
    C0 = C.copy()
    C0[range(ns), range(ns)] -= 2 * zeta * modal.omega * modal.gen_mass     # the scalar damping, kept as ratios
    md, tb = v.get("mode_damping"), v.get("damping_table")
    if md is None and tb is None:
        return FP.Structure(M, K, C0, ns, "viscous", zeta, scalar=True)
    kind = "structural" if str(v.get("damping_type", "g")).lower() == "g" else "viscous"
    f = np.sqrt(np.maximum(np.diag(K)[:ns] / np.diag(M)[:ns], 0)) / (2 * np.pi)
    if md is not None:
        d = np.asarray(_floats(md), float)
        if d.size == n_all and n_all != ns:
            d = d[np.asarray(nums) - 1]                        # one value per mode of the full list
        vals = FP.damping_spec(f, mode_damping=d)
        src = "mode_damping"
    else:
        t = _floats(tb)
        vals = FP.damping_spec(f, table=np.reshape(t, (-1, 2)), kind=kind)
        src = "damping_table"
    log(f"structural damping ({src}, {'g, structural' if kind == 'structural' else 'zeta, viscous'}): "
        + ", ".join(f"mode {n} {x:.4g}" for n, x in zip(nums, vals)))
    return FP.Structure(M, K, C0, ns, kind, vals, scalar=False)


# ----------------------------------------------------------------------------------------------------------
# flight path
# ----------------------------------------------------------------------------------------------------------
@dataclasses.dataclass
class Path:
    kind: str                 # speed | altitude | pairs
    V: np.ndarray             # TAS at the points
    rho: np.ndarray           # density at the points
    tp: np.ndarray | None     # strictly increasing solution parameter (None: speed sweep)
    columns: dict             # tas, eas, q, density, altitude, mach_flight, mach
    obj: object               # FP path object for the Newton refinement (parameter t)
    rho_speed: float = None   # density of a speed sweep

    def seed_t(self, extra) -> float:
        if self.kind == "altitude":
            return extra["altitude"]
        if self.kind == "pairs":
            return extra["t"]
        return extra["tas"]


def flight_path(v, case) -> Path:
    sw = str(v.get("sweep", "speed")).lower()
    dT = _dT(v)
    if sw == "altitude":
        a = _floats(v["altitudes"])
        h = np.sort(np.linspace(a[0], a[1], int(a[2])))[::-1]          # high -> low: speed increases
        V = np.array([case.mach * isa(x, dT).speed_of_sound for x in h])
        rho = np.array([isa(x, dT).density for x in h])
        tp = (h[0] - h) + 1.0
        cols = FP.flight_columns(V, rho, mach=case.mach, altitude=h, delta_temp=dT)
        return Path("altitude", V, rho, tp, cols, FP.AltitudePath(case.mach, dT))
    if sw == "pairs":
        p = _floats(v["sweep_pairs"])
        V = np.asarray(p[0::2], float)
        d = np.asarray(p[1::2], float)
        if str(v.get("pair_type", "density")).lower() == "altitude":
            rho = np.array([isa(x, dT).density for x in d])
            cols = FP.flight_columns(V, rho, mach=case.mach, altitude=d, delta_temp=dT, speed_of_sound=v.get("speed_of_sound"))
        else:
            rho = d
            cols = FP.flight_columns(V, rho, mach=case.mach, delta_temp=dT, speed_of_sound=v.get("speed_of_sound"))
        tp = np.arange(1, V.size + 1, dtype=float)
        return Path("pairs", V, rho, tp, cols, FP.PairPath(V, rho))
    rho, h = _speed_density(v)
    V = velocity_range(v)
    cols = FP.flight_columns(V, rho, mach=case.mach, altitude=h, delta_temp=dT, speed_of_sound=v.get("speed_of_sound"))
    return Path("speed", V, np.full(V.size, rho), None, cols, FP.SpeedPath(rho), rho)


def _point_columns(path: Path, p, v, case) -> dict:
    """Flight columns of a point of a speed sweep (``altitude`` of the config, or ISA of the density)."""
    rho, h = _speed_density(v)
    c = FP.flight_columns(np.array(p.velocity), np.array(p.density), mach=case.mach, altitude=h,
                          delta_temp=_dT(v), speed_of_sound=v.get("speed_of_sound"))
    return {k: float(x) for k, x in c.items()}


def _path_critical(r):
    """On a flight path the critical point is the first instability along the path (e.g. the highest altitude of
    an altitude sweep), not the lowest TAS."""
    def crit():
        fl = [p for p in r.points if p.kind in ("flutter", "divergence", "unstable-at-start")]
        fl = fl or [p for p in r.points if p.kind == "weak-crossing" and p.g_slope >= 0]   # as FlutterResult.critical
        return min(fl, key=lambda p: getattr(p, "_t", p.velocity)) if fl else None
    r.critical = crit


# ----------------------------------------------------------------------------------------------------------
# one method on the path
# ----------------------------------------------------------------------------------------------------------
def _aero(m, tab, rfa):
    return FP.Aero(rfa=rfa) if m == "p" else FP.Aero(table=tab)


def solve_path(m, st, tab, rfa, path: Path, names, v, case):
    """Run method ``m`` on ``path``; returns (result, per-point extras) with identified points."""
    if path.kind == "speed":
        r = FP.solve(m, st, tab, path.rho_speed, path.V, rfa=rfa, names=names)
    else:
        r = FP.solve(m, st, tab, float(path.rho[0]), path.V, rfa=rfa, names=names, densities=path.rho,
                     sweep=path.tp)
    if "weak_crossing_g" in v and v["weak_crossing_g"] is not None:
        r.weak_g = float(v["weak_crossing_g"])
    if path.kind == "speed":
        identify(r)
        FP._relabel_divergence(r) if m in ("p",) else None
        extras = [_point_columns(path, p, v, case) for p in r.points]
    else:
        pts, extras = FP.path_identify(r, path.tp, path.columns)
        for p, e in zip(pts, extras):
            p._t = e["t"]
        r.points = pts
        _path_critical(r)
        r.diagnostics.append(f"{path.kind} sweep: the density varies along the path ({path.rho.min():.5g} .. "
                             f"{path.rho.max():.5g} kg/m^3): every point of the sweep has its own density, altitude, EAS "
                             "and dynamic pressure")
    return r, extras


def _seed_vector(r, p, path: Path):
    if r.vectors is None:
        return None
    try:
        b = int(p.branch)
        if path.kind == "speed":
            Vb = r.V[:, b]
            i = int(np.nanargmin(np.abs(Vb - p.velocity)))
        else:
            i = int(np.argmin(np.abs(path.tp - p._t)))
        q = np.asarray(r.vectors[i, :, b], complex)
        return q if np.all(np.isfinite(q)) and np.any(q != 0) else None
    except Exception:                                                    # noqa: BLE001
        return None


def refine_point(aero, mats, path: Path, r, p, extra):
    """Newton boundary of the identified point ``p`` (flutter on the path, divergence at its density); None when
    it does not converge or lands more than 5 % from the sweep crossing (coarse pairs: off the bracketing segment)."""
    if p.kind == "divergence":
        b = FP.refine_divergence(aero, mats, p.density, p.velocity)
    elif p.kind in ("flutter", "weak-crossing") and p.freq_hz > 0:
        try:
            b = FP.refine_flutter(aero, mats, path.obj, path.seed_t(extra), 2 * np.pi * p.freq_hz,
                                  _seed_vector(r, p, path))
        except (np.linalg.LinAlgError, ValueError):
            return None
    else:
        return None
    if b is None or not b.converged or not np.isfinite(b.V):
        return None
    if abs(b.V - p.velocity) <= ACCEPT_V * max(p.velocity, 1e-9) and abs(b.rho - p.density) <= 0.1 * p.density:
        return b
    if path.kind == "pairs" and _in_pair_bracket(path, p, b):
        return b
    return None


def _in_pair_bracket(path: Path, p, b) -> bool:
    """Coarse speed-density pairs: the sweep crossing is a linear read-off between the two pairs whose g changes
    sign, so it can sit more than 5 % from the exact boundary.  The Newton point is then accepted when it lies on
    that same segment (flutter: path parameter between the pair indices; divergence: speed between the pair
    speeds at the point's density)."""
    t = getattr(p, "_t", None)
    if t is None or path.tp is None or path.tp.size < 2:
        return False
    j = int(np.clip(np.searchsorted(path.tp, t) - 1, 0, path.tp.size - 2))
    lo, hi = path.tp[j], path.tp[j + 1]
    eps = 1e-6 * (hi - lo)
    if b.kind == "divergence":
        v0, v1 = sorted((float(path.V[j]), float(path.V[j + 1])))
        return v0 - 1e-6 * v1 <= b.V <= v1 * (1 + 1e-6)
    return lo - eps <= float(b.t) <= hi + eps


def standard_boundary(out, m, r, case, tab, rho):
    """Standard route: the Newton solution of the method's flutter equation at the critical crossing (pk, g: the
    PK equation with the route's viscous damping; k: without it, as the K method solves), or the exact static
    divergence ``det(K - q Re Q(0)) = 0`` of a divergence point.  It only adds the summary key
    ``flutter_<m>_boundary``; the sweep crossing stays the reported point (``flutter_<m>``).  Not for p (RFA)."""
    if m not in ("pk", "k", "g") or tab is None:
        return
    c = r.critical()
    if c is None or c.kind not in ("flutter", "divergence"):
        return
    M, K = np.asarray(case.M, float), np.asarray(case.K, float)
    C = np.zeros_like(M) if m == "k" else np.asarray(case.C(), float)
    mats = (M, K, C, None)
    aero = FP.Aero(table=tab)
    try:
        if c.kind == "divergence":
            b = FP.refine_divergence(aero, mats, rho, c.velocity)
        else:
            vec = None
            if r.vectors is not None:
                Vb = r.V[:, c.branch]
                if np.isfinite(Vb).any():
                    q = np.asarray(r.vectors[int(np.nanargmin(np.abs(Vb - c.velocity))), :, c.branch], complex)
                    vec = q if np.all(np.isfinite(q)) and np.any(q != 0) else None
            b = FP.refine_flutter(aero, mats, FP.SpeedPath(rho), c.velocity, 2 * np.pi * c.freq_hz, vec)
    except (np.linalg.LinAlgError, ValueError):
        b = None
    ok = (b is not None and b.converged and np.isfinite(b.V) and abs(b.V - c.velocity) <= ACCEPT_V * c.velocity
          and (c.kind == "divergence" or abs(b.freq_hz - c.freq_hz) <= 0.1 * max(c.freq_hz, 1e-9)))
    if not ok and c.kind == "flutter" and m in ("pk", "g"):
        fb = _bracket_refine(m, r, c, M, K, C, tab, rho)
        if fb is not None:
            Vb, fhz, kb, lo, hi = fb
            out.summary[f"flutter_{m}_boundary"] = {
                "kind": "flutter", "V_tas": R._num(Vb), "f_hz": R._num(fhz), "k": R._num(kb), "density": R._num(rho),
                "q": R._num(0.5 * rho * Vb * Vb), "converged": False, "iterations": 0, "residual": None,
                "source": ("refined sweep of the method inside the bracketing interval (the Newton solution did "
                           "not converge, e.g. at a frequency coalescence where the root is not smooth in V)")}
            out.log(f"  ({m}) Newton boundary did not converge for the flutter point (coalescence: the root is not "
                    f"smooth in V); refined {m} sweep inside [{lo:.4g}, {hi:.4g}] m/s: flutter V = {Vb:.4f} m/s, "
                    f"f = {fhz:.4f} Hz (flutter_{m}_boundary.V_tas); the sweep crossing {c.velocity:.4f} m/s is the "
                    f"reported flutter speed (flutter_{m}.velocity), difference {100 * (Vb / c.velocity - 1):+.3f} %")
            return
    if not ok:
        out.log(f"  ({m}) Newton boundary not accepted for the {c.kind} point (not converged or more than "
                f"{100 * ACCEPT_V:.0f} % / 10 % from the sweep crossing); the sweep crossing is reported")
        return
    out.summary[f"flutter_{m}_boundary"] = {
        "kind": b.kind, "V_tas": R._num(b.V), "f_hz": R._num(b.freq_hz), "k": R._num(b.k), "density": R._num(b.rho),
        "q": R._num(b.q), "converged": bool(b.converged), "iterations": int(b.iterations),
        "residual": R._num(b.residual, 3),
        "source": ("exact static divergence det(K - q Re Q(0)) = 0" if b.kind == "divergence" else
                   "Newton solution of the flutter equation of the method, seeded by the sweep crossing")}
    out.log(f"  Newton boundary ({m}): {b.kind} V = {b.V:.4f} m/s, f = {b.freq_hz:.4f} Hz "
            f"(flutter_{m}_boundary.V_tas); the sweep crossing {c.velocity:.4f} m/s is the reported "
            f"{c.kind} speed (flutter_{m}.velocity), difference {100 * (b.V / c.velocity - 1):+.3f} % "
            "(the sweep crossing is a linear read-off between sweep speeds; quote either with this tolerance)")


def _bracket_refine(m, r, c, M, K, C, tab, rho, n=21):
    """Fallback of :func:`standard_boundary` when Newton does not converge on a flutter point (a frequency
    coalescence makes the root a square-root function of V there): the method's own sweep is repeated twice on
    ``n`` speeds, first between the two sweep speeds that bracket the crossing, then over one step around the
    crossing found; the upward flutter crossing nearest the sweep crossing (frequency within 10 %) is returned as
    ``(V, f_hz, k, lo, hi)``, None when there is none inside the bracket."""
    from ..flutter import g_method, pk_method
    Vb = r.V[:, c.branch]
    Vb = Vb[np.isfinite(Vb)]
    below, above = Vb[Vb < c.velocity], Vb[Vb > c.velocity]
    if not below.size or not above.size:
        return None
    lo, hi = float(below.max()), float(above.min())
    fun = pk_method if m == "pk" else g_method
    a, z, best = lo, hi, None
    for _ in range(2):
        try:
            rr = fun(M, K, tab, rho, np.linspace(a, z, n), C=C)
            identify(rr)
        except (np.linalg.LinAlgError, ValueError):
            return None
        cand = [p for p in rr.points if p.kind == "flutter" and not p.g_slope < 0 and lo <= p.velocity <= hi
                and abs(p.freq_hz - c.freq_hz) <= 0.1 * max(c.freq_hz, 1e-9)]
        if not cand:
            break
        best = min(cand, key=lambda p: abs(p.velocity - c.velocity))
        step = (z - a) / (n - 1)
        a, z = max(lo, best.velocity - step), min(hi, best.velocity + step)
    if best is None:
        return None
    return float(best.velocity), float(best.freq_hz), float(best.k), lo, hi


def _pk_confirms(p, r, mats, tab, rho) -> tuple[bool, str]:
    """Does the PK equation with the tabulated GAFs have the p-method crossing ``p``?  1) Newton on
    ``det(-w^2 M + i w C + K - q Q(k)) = 0`` seeded at the crossing (accepted within ACCEPT_V in speed and 10 % in
    frequency); 2) else a PK sweep over +-10 % of the crossing speed with a crossing of the same direction there."""
    from ..flutter import ARTEFACT_KINDS, identify, pk_method
    n = mats[0].shape[0]
    vec = None
    if r.vectors is not None and r.vectors.shape[1] == n:
        Vb = r.V[:, p.branch]
        if np.isfinite(Vb).any():
            q = np.asarray(r.vectors[int(np.nanargmin(np.abs(Vb - p.velocity))), :, p.branch], complex)
            vec = q if np.all(np.isfinite(q)) and np.any(q != 0) else None
    try:
        b = FP.refine_flutter(FP.Aero(table=tab), mats, FP.SpeedPath(rho), p.velocity, 2 * np.pi * p.freq_hz, vec)
        if (b.converged and abs(b.V - p.velocity) <= ACCEPT_V * p.velocity
                and abs(b.freq_hz - p.freq_hz) <= 0.1 * max(p.freq_hz, 1e-9)):
            return True, f"PK Newton V = {b.V:.4g} m/s, f = {b.freq_hz:.4g} Hz"
    except (np.linalg.LinAlgError, ValueError):
        pass
    try:
        Vs = np.linspace(0.9, 1.1, 9) * p.velocity
        pr = pk_method(mats[0], mats[1], tab, rho, Vs, C=mats[2], Kh=mats[3])
        identify(pr)
        up = not p.g_slope < 0
        for q in pr.points:
            if (q.kind in ARTEFACT_KINDS and (not q.g_slope < 0) == up
                    and abs(q.velocity - p.velocity) <= ACCEPT_V * p.velocity
                    and abs(q.freq_hz - p.freq_hz) <= 0.1 * max(p.freq_hz, 1e-9)):
                return True, f"PK sweep crossing V = {q.velocity:.4g} m/s, f = {q.freq_hz:.4g} Hz"
    except (np.linalg.LinAlgError, ValueError):
        pass
    return False, (f"no PK root with g = g_struct within {100 * ACCEPT_V:.0f} % in speed / 10 % in frequency "
                   "(Newton from the crossing and a PK sweep over +-10 %)")


def rfa_artefact_check(out, r, case, tab, rho, rfa=None, mats=None) -> list:
    """p method (Roger RFA): every crossing (flutter, weak, hump recovery) is checked against the PK equation with
    the tabulated GAFs at the same speed (:func:`_pk_confirms`).  Unconfirmed crossings exist only in the rational
    approximation: they are labelled ``rfa-artefact`` (kept in the output and the crossings table, never critical)
    and a warning says what to do.  ``mats`` = (M, K, C) of the p system (default: the case's); the p system has no
    hysteretic term, so neither has the check.  Returns the list of artefacts ``[(branch, V, reason)]``."""
    from ..flutter import ARTEFACT_KINDS, _apply_artefacts
    pts = [p for p in r.points if p.kind in ARTEFACT_KINDS]
    if tab is None or not pts:
        return []
    if mats is None:
        mats = (case.M, case.K, case.C())
    mats = tuple(np.asarray(x, float) for x in mats[:3]) + (None,)
    if np.asarray(tab.Q).shape[1] < mats[0].shape[0]:
        return []
    bad = []
    for p in sorted(pts, key=lambda p: p.velocity):
        ok, why = _pk_confirms(p, r, mats, tab, rho)
        nm = r.names[p.branch] if p.branch < len(r.names) else f"mode {p.branch + 1}"
        out.log(f"  p crossing {p.kind} {nm} V = {p.velocity:.4f} m/s f = {p.freq_hz:.4f} Hz: "
                + (f"confirmed by the PK equation ({why})" if ok else f"NOT confirmed - rfa artefact ({why})"))
        if not ok:
            bad.append((p.branch, float(p.velocity), why))
    r.artefacts = bad
    if bad:
        _apply_artefacts(r)
        err = float(getattr(rfa, "fit_error", np.nan)) if rfa is not None else float("nan")
        nm = lambda b: r.names[b] if b < len(r.names) else f"mode {b + 1}"          # noqa: E731
        r.diagnostics.append(
            f"p method: {len(bad)} crossing(s) are not solutions of the PK equation with the tabulated GAFs ("
            + ", ".join(f"{nm(b)} at V = {v:.4g} m/s" for b, v, _ in bad[:5]) + (" ..." if len(bad) > 5 else "")
            + f"): artefacts of the rational approximation (RFA fit error {err:.3g}), labelled rfa-artefact and "
            "never critical.  Remedies: more lags (nlag), lag-root optimisation (rfa_lag_opt true), or a k list "
            "limited to / denser in the range the modes use; compare with the PK method")
        # an RFA that invents crossings can also lose real ones: compare the critical point with PK on the same table
        try:
            from ..flutter import identify, pk_method
            Vs = np.unique(np.asarray(r.V, float)[np.isfinite(r.V)])
            pr = pk_method(mats[0], mats[1], tab, rho, Vs, C=mats[2])
            identify(pr)
            cp, c = pr.critical(), r.critical()
            if cp is not None and cp.kind != "unstable-at-start" and (
                    c is None or cp.velocity < (1.0 - ACCEPT_V) * c.velocity
                    or (cp.kind != c.kind and cp.velocity < c.velocity)):
                msg = (f"p method: the PK method on the same GAF table has {cp.kind} at V = {cp.velocity:.4g} m/s "
                       f"(f = {cp.freq_hz:.4g} Hz, {nm(cp.branch)}), below the p-method critical point "
                       + (f"({c.kind} at {c.velocity:.4g} m/s)" if c is not None else "(none)")
                       + ": this RFA also loses a real crossing, so the p-method boundary is not usable; "
                       "use PK or refit the RFA (nlag, rfa_lag_opt true, k list)")
                r.diagnostics.append(msg)
                out.log(f"  warning: {msg}")
                out.summary["flutter_p_pk_check"] = {"kind": cp.kind, "velocity": R._num(cp.velocity),
                                                     "freq_hz": R._num(cp.freq_hz), "mode": int(cp.branch) + 1}
        except (np.linalg.LinAlgError, ValueError):
            pass
    return bad


def _bnd_columns(b, path: Path, v, case) -> dict:
    if path.kind == "altitude":
        h, dT = b.t, _dT(v)
    elif path.kind == "pairs" and "altitude" in path.columns:
        h = float(np.interp(b.t, path.tp, path.columns["altitude"]))
        dT = _dT(v)
    else:
        h, dT = (_speed_density(v)[1] if path.kind == "speed" else None), _dT(v)
    c = FP.flight_columns(np.array(b.V), np.array(b.rho), mach=case.mach, altitude=h, delta_temp=dT,
                          speed_of_sound=None if path.kind == "altitude" else v.get("speed_of_sound"))
    return {k: float(x) for k, x in c.items()}


def boundary_summary(b, cols, nums, names) -> dict:
    return {"kind": b.kind, "V_tas": R._num(b.V), "V_eas": R._num(cols["eas"]), "q": R._num(cols["q"]),
            "f_hz": R._num(b.freq_hz), "k": R._num(b.k), "density": R._num(b.rho),
            "altitude": R._num(cols["altitude"]), "mach": R._num(cols.get("mach", np.nan)),
            "mach_flight": R._num(cols["mach_flight"]), "converged": bool(b.converged),
            "iterations": int(b.iterations), "residual": R._num(b.residual, 3),
            "source": "Newton solution of the flutter equation of the method, seeded by the sweep crossing"}


def participation_dict(M, q, names, nums) -> dict:
    P = FP.participation(M, q)
    lab = [names[i] if i < len(names) else f"dof {i + 1}" for i in range(len(q))]
    return {"modes": lab, "factor": R.jlist(P["factor"], 5), "amplitude": R.jlist(P["amplitude"], 5),
            "phase_deg": R.jlist(P["phase_deg"], 5), "pair": "+".join(lab[i] for i in P["pair"]),
            "sum": R._num(float(np.sum(P["factor"])), 10),
            "definition": "factor_i = Re(conj(q_i) (M q)_i) / (q^H M q): share of mode i in the kinetic-energy "
                          "norm of the flutter motion q (sums to 1); amplitude |q_i| (largest 1), phase relative to it"}


# ----------------------------------------------------------------------------------------------------------
# writers
# ----------------------------------------------------------------------------------------------------------
def _curves(out, name, x, curves, title, xlabel, ylabel, meta):
    out.data(f"curves_{name}", {"x": R.jlist(x, 7), "curves": {k: R.jlist(c, 7) for k, c in curves.items()},
                                "xlabel": xlabel, "ylabel": ylabel, "logy": False, "meta": meta}, "curves", title)


def write_readoff(out, key, title, r, path: Path, levels, st):
    rows = FP.readoff(r, levels) if path.kind == "speed" else FP.readoff(r, levels, path.tp, path.columns)
    if path.kind == "speed":
        for row in rows:
            if np.isfinite(row["velocity"]):
                c = FP.flight_columns(np.array(row["velocity"]), np.array(row["density"]))
                row["eas"], row["q"] = float(c["eas"]), float(c["q"])
    clean = [{k: (R._num(x) if isinstance(x, (float, np.floating)) else x) for k, x in rw.items()} for rw in rows]
    note = ("assumed structural damping read-off: lowest crossing of g = g_s on the V-g curves of this solution "
            "(which already holds the configured structural damping); a read-off of the existing curves, not a "
            "re-solution with the damping g_s")
    _curves(out, f"readoff_{key}", [rw["g_s"] for rw in rows],
            {"V_f": [rw["velocity"] for rw in rows], "f_f": [rw["freq_hz"] for rw in rows],
             "V_eas": [rw.get("eas", np.nan) for rw in rows], "mode": [rw["mode"] for rw in rows]},
            f"{title}: flutter speed at assumed damping g_s (read-off)", "assumed structural damping g_s",
            "V_f [m/s] (TAS), f_f [Hz], V_eas [m/s], mode", {"note": note, "method": key, "rows": clean})
    out.log(f"  assumed-damping read-off ({key}; read-off of the V-g curves, not a re-solution):")
    for rw in rows:
        out.log(f"    g_s = {rw['g_s']:.3g}: " + ("none" if rw["kind"] is None else
                f"{rw['kind']} V = {rw['velocity']:.2f} m/s, f = {rw['freq_hz']:.3f} Hz, mode {rw['mode']}"))
    return rows


def plot_path(out, key, title, r, path: Path):
    plt = R._plt()
    if path.kind == "altitude":
        x, xl = path.columns["altitude"], "altitude [m]"
    else:
        x, xl = path.tp, "pair index (speed-density pair)"
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(7, 6))
    for b in range(r.nbranch):
        lab = r.names[b] if b < len(r.names) else f"branch {b + 1}"
        ax[0].plot(x, r.g[:, b], lw=1.2, label=lab)
        ax[1].plot(x, r.freq[:, b], lw=1.2)
    ax[0].axhline(0, color="k", lw=0.6)
    ax[0].set_ylabel("damping g")
    ax[1].set_ylabel("frequency [Hz]")
    ax[1].set_xlabel(xl)
    for a in ax:
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    if path.kind == "altitude":
        ax[0].invert_xaxis()
    fig.suptitle(f"{title}: {path.kind} sweep")
    out.savefig(fig, f"flutter_path_{key}.png", f"{title}: damping and frequency along the {path.kind} sweep")


def _sens_figure(out, key, title, rows):
    rel = [rw for rw in rows if rw.get("dV_pct_per_pct") is not None and np.isfinite(rw["dV_pct_per_pct"])]
    if not rel:
        return
    rel = sorted(rel, key=lambda rw: -abs(rw["dV_pct_per_pct"]))[:15][::-1]
    plt = R._plt()
    fig, ax = plt.subplots(figsize=(7.5, 0.35 * len(rel) + 1.4))
    ax.barh([rw["name"] for rw in rel], [rw["dV_pct_per_pct"] for rw in rel], color="#4c72b0")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("% change of V_f per 1 % change of the parameter")
    ax.grid(alpha=0.3, axis="x")
    ax.set_title(f"{title}: flutter speed sensitivities", fontsize=10)
    out.savefig(fig, f"sensitivity_{key}.png", f"{title}: ranked V_f sensitivities")


# ----------------------------------------------------------------------------------------------------------
# sensitivities and variations
# ----------------------------------------------------------------------------------------------------------
def _crit_of(m, st, tab, rfa, rho, V, names, v, case):
    """Full re-solution (sweep + identification) with the method; returns (critical point, result)."""
    path = Path("speed", V, np.full(V.size, rho), None, {}, FP.SpeedPath(rho), rho)
    r = FP.solve(m, st, tab, rho, V, rfa=rfa, names=names)
    if "weak_crossing_g" in v and v["weak_crossing_g"] is not None:
        r.weak_g = float(v["weak_crossing_g"])
    identify(r)
    if m == "p":
        FP._relabel_divergence(r)
    return r.critical(), r, path


def run_sensitivity(out, key, title, m, st, aero, tab, rfa, b, rho, names, vparams, v, case, V):
    # mode_frequency / mode_mass / density variations are already standard parameters (freq_i, mass_i, density)
    params = FP.standard_params(st, rho, names)
    for p in vparams:
        if p.name == "density" or p.name.startswith(("mode_frequency_", "mode_mass_")):
            continue
        if p.name.startswith("damping_") and np.any(st.values != 0):
            # the damping variation replaces the damping by a uniform value (baseline 0); at a damped baseline
            # its sensitivity is taken as a uniform increment on the baseline values (same type only)
            dk = p.name.split("_", 1)[1]
            if (dk == "g") != (st.kind == "structural") or st.scalar:
                out.log(f"  sensitivity ({key}): uniform {dk} increment left out (the baseline damping is of the "
                        f"other type); the per-mode damping parameters cover it")
                continue

            def inc(s, r, x):
                s = s.copy()
                s.values = s.values + x
                return s, r
            p = FP.Param(p.name, f"uniform damping {dk} increment on all modes", 0.0, "-", inc, relative=False,
                         step_abs=p.step_abs)
        params.append(p)
    t0 = time.perf_counter()
    rows = FP.sensitivity(aero, b, st, rho, m, params)
    ta = time.perf_counter() - t0
    fdm = str(v.get("sensitivity_fd", "newton")).lower()
    t0 = time.perf_counter()
    if fdm == "newton":
        fd = FP.sensitivity_fd(aero, b, st, rho, m, params)
    elif fdm == "sweep":
        fd = []
        for p in params:
            h = 1e-2 * abs(p.value) if p.value != 0 else 1e-2 * 10 * p.step_abs
            vs = []
            for x in (p.value + h, p.value - h):
                s2, r2 = p.apply(st, rho, x)
                c, _, _ = _crit_of(m, s2, tab, rfa, r2, V, names, v, case)
                vs.append(np.nan if c is None else c.velocity)
            fd.append({"name": p.name, "dV_dp_fd": (vs[0] - vs[1]) / (2 * h), "dfreq_dp_fd": np.nan})
    else:
        fd = []
    tf = time.perf_counter() - t0
    fdd = {r_["name"]: r_ for r_ in fd}
    for rw in rows:
        f = fdd.get(rw["name"])
        if f is not None:
            rw["dV_dp_fd"] = f["dV_dp_fd"]
            rw["dfreq_dp_fd"] = f["dfreq_dp_fd"]
            den = max(abs(f["dV_dp_fd"]), 1e-9 * b.V / max(abs(rw["value"]), 1e-12)) if np.isfinite(
                f["dV_dp_fd"]) else np.nan
            rw["rel_err_V"] = abs(rw["dV_dp"] - f["dV_dp_fd"]) / den if np.isfinite(den) else np.nan
    rows.sort(key=lambda rw: -(abs(rw["dV_pct_per_pct"]) if np.isfinite(rw["dV_pct_per_pct"])
                              else abs(rw["dV_per_step"]) / max(b.V, 1e-9) * 100 * 0.01))
    for i, rw in enumerate(rows):
        rw["rank"] = i + 1
        if np.isfinite(rw["dV_pct_per_pct"]):
            rw["statement"] = (f"1 % change of {rw['label']} moves V_f by {rw['dV_pct_per_pct']:+.4g} % "
                               f"(f_f by {rw['df_pct_per_pct']:+.4g} %)")
        else:
            p = next(p for p in params if p.name == rw["name"])
            unit = f" {p.unit}" if p.unit not in ("-", "") else ""
            rw["statement"] = f"+{p.step_abs:g}{unit} of {rw['label']} moves V_f by {rw['dV_per_step']:+.4g} m/s"
    clean = [{k: (R._num(x) if isinstance(x, (float, np.floating)) else x) for k, x in rw.items()} for rw in rows]
    errs = [rw["rel_err_V"] for rw in rows if np.isfinite(rw.get("rel_err_V", np.nan))
            and abs(rw.get("dV_pct_per_pct", 0) if np.isfinite(rw.get("dV_pct_per_pct", np.nan)) else 1) > 1e-6]
    data = {"method": key, "kind_of_boundary": b.kind, "V_f": R._num(b.V), "f_f": R._num(b.freq_hz),
            "density": R._num(rho), "check": fdm, "max_rel_err_V": R._num(max(errs)) if errs else None,
            "time_analytic_s": R._num(ta, 3), "time_check_s": R._num(tf, 3),
            "definition": "dV_dp, dfreq_dp: analytic derivatives of the flutter speed [m/s per unit] and frequency "
                          "[Hz per unit] from the left / right eigenvectors of the flutter equation at the Newton "
                          "boundary (Q(k = omega b / V) and dQ/dk of the method's aerodynamics); dV_pct_per_pct: % "
                          "change of V_f per 1 % change of the parameter; dV_per_step: m/s per +step of a parameter "
                          "with zero baseline; *_fd: central differences of the full Newton re-solution (check)",
            "rows": clean}
    out.data(f"sensitivity_{key}", data, "flutter_sensitivity", f"{title}: flutter sensitivities")
    _sens_figure(out, key, title, rows)
    out.log(f"  sensitivities ({key}, analytic {ta:.2f} s, check '{fdm}' {tf:.2f} s"
            + (f", max relative error {max(errs):.2e}" if errs else "") + "):")
    for rw in rows[:8]:
        out.log("    " + rw["statement"])
    out.summary[f"flutter_{key}_sensitivity"] = {
        "top": [rw["statement"] for rw in rows[:5]], "max_rel_err_V": data["max_rel_err_V"], "check": fdm}
    return rows


def run_variations(out, key, title, m, st, aero, tab, rfa, b0, c0, rho, names, vlist, v, case, V):
    """Boundary over the variation value(s): full sweep and identification per value, then the Newton boundary
    from that crossing (accepted within 5 %)."""
    mats0 = st.matrices(m)
    (p1, vals1, d1) = vlist[0]
    grid2 = vlist[1] if len(vlist) > 1 else None
    vals2 = grid2[1] if grid2 else [None]
    Vf = np.full((len(vals1), len(vals2)), np.nan)
    Ff, Md, Vs = Vf.copy(), Vf.copy(), Vf.copy()
    kinds = [[None] * len(vals2) for _ in vals1]
    t0 = time.perf_counter()
    for i, x1 in enumerate(vals1):
        for j, x2 in enumerate(vals2):
            s2, r2 = p1.apply(st, rho, x1)
            if grid2:
                s2, r2 = grid2[0].apply(s2, r2, x2)
            c, r, path = _crit_of(m, s2, tab, rfa, r2, V, names, v, case)
            if c is None:
                continue
            kinds[i][j] = c.kind
            Vs[i, j], Ff[i, j], Md[i, j] = c.velocity, c.freq_hz, c.branch + 1
            Vf[i, j] = c.velocity
            if c.kind in ("flutter", "divergence"):
                bb = refine_point(aero, s2.matrices(m), path, r, c, {"tas": c.velocity})
                if bb is not None:
                    Vf[i, j], Ff[i, j] = bb.V, bb.freq_hz
    dt = time.perf_counter() - t0
    del mats0
    if grid2:
        curves = {}
        for j, x2 in enumerate(vals2):
            curves[f"V_f:{j + 1}"] = Vf[:, j]
        for j, x2 in enumerate(vals2):
            curves[f"f_f:{j + 1}"] = Ff[:, j]
        for j, x2 in enumerate(vals2):
            curves[f"mode:{j + 1}"] = Md[:, j]
    else:
        curves = {"V_f": Vf[:, 0], "f_f": Ff[:, 0], "mode": Md[:, 0], "V_f_sweep": Vs[:, 0]}
    meta = {"method": key, "variation1": d1, "values1": [R._num(x) for x in vals1], "time_s": R._num(dt, 3),
            "baseline_V_f": R._num(b0.V if b0 is not None else (c0.velocity if c0 is not None else np.nan)),
            "note": "V_f: Newton boundary seeded by the crossing of a full re-solution (sweep + identification) "
                    "at each value; V_f_sweep: the sweep crossing; mode: critical branch (1-based)"}
    if grid2:
        meta["variation2"] = grid2[2]
        meta["values2"] = [R._num(x) for x in vals2]
        meta["columns"] = "V_f:j, f_f:j, mode:j belong to values2[j-1]"
    for p, _, _ in vlist:
        if p.name.startswith("point_mass"):
            meta["point_mass"] = (f"{p.label}: added to the generalized mass as Delta M = Phi_p^T m Phi_p on the "
                                  f"retained modes at node {p.node + 1} (rigid offset {p.offset:.4g} m, no rotary "
                                  "inertia); the mode shapes are not recomputed (Rayleigh-Ritz approximation that "
                                  "degrades as the mass grows relative to the modal masses)")
    meta["rows"] = [{"value1": R._num(x1), **({"value2": R._num(x2)} if grid2 else {}),
                     "kind": kinds[i][j] or "none", "V_f": R._num(Vf[i, j]), "f_f": R._num(Ff[i, j]),
                     "mode": int(Md[i, j]) if np.isfinite(Md[i, j]) else 0, "V_f_sweep": R._num(Vs[i, j])}
                    for i, x1 in enumerate(vals1) for j, x2 in enumerate(vals2)]
    _curves(out, f"variation_{key}", vals1, curves, f"{title}: flutter boundary versus {d1}", d1,
            "V_f [m/s], f_f [Hz], critical mode", meta)
    plt = R._plt()
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for j, x2 in enumerate(vals2):
        lab = None if not grid2 else f"{grid2[2]} = {x2:g}"
        ax[0].plot(vals1, Vf[:, j], "o-", lw=1.2, ms=3, label=lab)
        ax[1].plot(vals1, Ff[:, j], "o-", lw=1.2, ms=3, label=lab)
    ax[0].set_ylabel("flutter speed V_f [m/s]")
    ax[1].set_ylabel("flutter frequency f_f [Hz]")
    for a in ax:
        a.set_xlabel(d1)
        a.grid(alpha=0.3)
    if grid2:
        ax[0].legend(fontsize=7)
    fig.suptitle(f"{title}: parametric variation")
    fig.tight_layout()
    out.savefig(fig, f"curves_variation_{key}.png", f"{title}: flutter boundary versus {d1}")
    out.log(f"  variation ({key}): {len(vals1) * len(vals2)} re-solutions in {dt:.1f} s")
    for i, x1 in enumerate(vals1):
        out.log(f"    {d1} = {x1:g}: " + ", ".join(
            f"V_f = {Vf[i, j]:.2f} m/s, f_f = {Ff[i, j]:.3f} Hz, mode {int(Md[i, j]) if np.isfinite(Md[i, j]) else 0}"
            + (f" ({grid2[2]} = {x2:g})" if grid2 else "") for j, x2 in enumerate(vals2)))


# ----------------------------------------------------------------------------------------------------------
# boundary versus Mach
# ----------------------------------------------------------------------------------------------------------
def _matched_divergence(qD, mach, dT, h_range=None):
    """Altitude where 0.5 rho(h) (M a(h))^2 = q_D (bisection on ISA); None outside ``h_range`` (default
    ``MATCHED_H_LO..MATCHED_H_HI`` = -1..20 km)."""
    def f(h):
        a = isa(h, dT)
        return 0.5 * a.density * (mach * a.speed_of_sound) ** 2 - qD
    lo, hi = h_range if h_range is not None else (MATCHED_H_LO, MATCHED_H_HI)
    flo, fhi = f(lo), f(hi)
    if np.sign(flo) == np.sign(fhi):
        return None
    for _ in range(80):
        hm = 0.5 * (lo + hi)
        fm = f(hm)
        if np.sign(fm) == np.sign(flo):
            lo, flo = hm, fm
        else:
            hi = hm
        if hi - lo < 0.01:
            break
    return 0.5 * (lo + hi)


MATCHED_H_LO, MATCHED_H_HI = -1000.0, 20000.0      # default altitude range of the matched-point search [m]


def matched_alt_range(v) -> tuple[float, float]:
    """Altitude range [m] of the matched-point search: key ``matched_alt_range lo, hi`` (default
    ``MATCHED_H_LO, MATCHED_H_HI``).  Validated by ``flutter_spec.flutter_param_rules``."""
    r = v.get("matched_alt_range") if hasattr(v, "get") else None
    if r is None:
        lo, hi = limits()                       # a table (atmosphere_file) may be shorter than the default range
        return max(MATCHED_H_LO, lo), min(MATCHED_H_HI, hi)
    r = _floats(r)
    if len(r) != 2 or not r[0] < r[1]:
        raise ValueError(f"matched_alt_range needs 'lo, hi' [m] with lo < hi, got {r}")
    return float(r[0]), float(r[1])


def _range_txt(h_range) -> str:
    return f"{h_range[0]:g}..{h_range[1]:g} m"


def _no_matched_reason(at_density, mach, dT, h_range=None):
    """Why :func:`flaap.flutter.matched_point` found no altitude: V_f(h) - M a(h) at the two ends of the search range
    (same sign at both ends = no crossing inside; the end values say on which side it would lie)."""
    ends = []
    for h in (h_range if h_range is not None else (MATCHED_H_LO, MATCHED_H_HI)):
        a = isa(h, dT)
        vf = at_density(a.density)
        ends.append((h, vf, mach * a.speed_of_sound))
    (hl, vl, al), (hh, vh, ah) = ends
    if vl is None or vh is None:
        bad = hl if vl is None else hh
        return (f"no matched altitude: the flutter root could not be followed by Newton to the density at "
                f"{bad / 1000:g} km")
    if vl < al and vh < ah:
        return (f"no matched altitude inside {hl / 1000:g}..{hh / 1000:g} km: V_f < M a at both ends "
                f"(V_f = {vh:.1f} m/s vs M a = {ah:.1f} m/s at {hh / 1000:g} km); the crossing lies above "
                f"{hh / 1000:g} km, outside the search range")
    if vl > al and vh > ah:
        return (f"no matched altitude inside {hl / 1000:g}..{hh / 1000:g} km: V_f > M a at both ends "
                f"(V_f = {vl:.1f} m/s vs M a = {al:.1f} m/s at {hl / 1000:g} km); the crossing lies below "
                f"{hl / 1000:g} km, outside the search range")
    return "no matched altitude: the bisection did not converge"


def matched_boundary(aero, mats, b, mach, dT, why=None, h_range=None):
    """Matched altitude of a flutter boundary at Mach ``mach``: :func:`flaap.flutter.matched_point` (bisection
    in altitude, each density solved by Newton continuation from the last boundary), then Newton on the
    fixed-Mach altitude path.  Returns (Boundary on the altitude path or None, bisection altitude or None).
    ``why`` (a list) receives one sentence saying why there is no matched point, when there is none.
    ``h_range`` (lo, hi) [m]: altitude range of the search (default ``MATCHED_H_LO, MATCHED_H_HI``)."""
    h_lo, h_hi = h_range if h_range is not None else (MATCHED_H_LO, MATCHED_H_HI)
    seed = [b]

    def newton(s, rho):
        try:
            bb = FP.refine_flutter(aero, mats, FP.SpeedPath(rho), s.V, s.omega, s.vector)
        except (np.linalg.LinAlgError, ValueError):
            return None
        return bb if (bb.converged and np.isfinite(bb.V) and bb.V > 0) else None

    def at_density(rho):
        """Newton continuation in log(density) from the nearest solved density (steps of at most 20 %)."""
        s = min(seed, key=lambda x: abs(math.log(x.rho / rho)))
        n = max(1, int(math.ceil(abs(math.log(rho / s.rho)) / math.log(1.2))))
        for r_ in s.rho * (rho / s.rho) ** (np.arange(1, n + 1) / n):
            bb = newton(s, float(r_))
            # a 20 % density step moves V_f by about 10 %: a larger jump is a switch to another root
            if bb is None or not 0.7 < bb.V / s.V < 1.5:
                return None
            s = bb
            seed.append(bb)
        return s.V
    hb = matched_point(at_density, mach, h_lo, h_hi, delta_temp=dT)
    if hb is None:
        if why is not None:
            why.append(_no_matched_reason(at_density, mach, dT, (h_lo, h_hi)))
        return None, None
    rho_b = isa(hb, dT).density
    s = min(seed, key=lambda x: abs(math.log(x.rho / rho_b)))
    try:
        bb = FP.refine_flutter(aero, mats, FP.AltitudePath(mach, dT), hb, s.omega, s.vector)
    except (np.linalg.LinAlgError, ValueError):            # e.g. Newton left the ISA range
        if why is not None:
            why.append(f"bisection altitude {hb:.0f} m found, Newton on the altitude path failed (left the ISA range; search range {_range_txt((h_lo, h_hi))})")
        return None, hb
    if bb.converged and abs(bb.t - hb) < 100.0:
        return bb, hb
    if why is not None:
        why.append(f"bisection altitude {hb:.0f} m found, Newton on the altitude path did not converge to within "
                   f"100 m of it (search range {_range_txt((h_lo, h_hi))})")
    return None, hb


def run_mach_list(out, v, case, st, methods, names, sweep_mach=False, tab0=None):
    from ..aero.rfa import fit_roger
    ml = _floats(v["mach_list"])
    dT = _dT(v)
    h_rng = matched_alt_range(v)
    out.summary["matched_alt_range"] = [h_rng[0], h_rng[1]]
    out.log(f"mach_list: matched-point altitude search range {_range_txt(h_rng)} (key matched_alt_range)")
    rho_s, h_s = _speed_density(v)
    if "mach_densities" in v and not sweep_mach:
        dens = _floats(v["mach_densities"])
    else:
        dens = [rho_s] * len(ml)
    V = velocity_range(v)
    rows = {m: [] for m in methods}
    for i_mach, (M_, rho) in enumerate(zip(ml, dens)):
        if i_mach:
            out.progress(i_mach, len(ml), "Mach numbers")
        from .aero_db import mach_case                  # aero_method auto: mesh and method of this Mach
        cM = mach_case(out, case, M_)
        t0 = time.perf_counter()
        if tab0 is not None and abs(M_ - case.mach) < 1e-12:
            tabM = tab0                                      # the table of the case is at this Mach
            out.log(f"mach_list: M = {M_:g} uses the GAF table of the case")
        else:
            tabM = R._gaf_table(out, cM, keep_cp=False)
            out.log(f"mach_list: GAF table at M = {M_:g} in {time.perf_counter() - t0:.1f} s")
        tg = time.perf_counter() - t0
        rfa = fit_roger(tabM, int(v.get("nlag", 4))) if "p" in methods else None
        for m in methods:
            aero = _aero(m, tabM, rfa)
            mats = st.matrices(m)
            c, r, path = _crit_of(m, st, tabM, rfa, rho, V, names, v, cM)
            row = {"mach": M_, "density": rho, "gaf_time_s": tg, "speed_upper_bound": np.nan, "kind": "none", "V_f": np.nan, "f_f": np.nan,
                   "q_f": np.nan, "V_eas": np.nan, "mode": 0, "newton": False, "matched_altitude": np.nan,
                   "matched_V": np.nan, "matched_V_eas": np.nan, "matched_f": np.nan, "matched_q": np.nan,
                   "matched_density": np.nan, "matched_mode": 0, "matched_bisection_altitude": np.nan,
                   "matched_status": "no instability" if c is None else "no Newton boundary at this Mach"}
            why = []
            if c is not None and c.kind == "unstable-at-start":
                # This speed is only an upper bound. It must not enter a root bracket.
                row.update(kind=c.kind, mode=int(c.branch)+1, speed_upper_bound=float(c.velocity),
                           matched_status="below speed range, lower the minimum sweep speed")
                out.log(f"  M = {M_:g}, {m}: already unstable at {c.velocity:.5g} m/s, onset unresolved")
                rows[m].append(row)
                continue
            if c is not None:
                b = refine_point(aero, mats, path, r, c, {"tas": c.velocity})
                Vf, ff = (b.V, b.freq_hz) if b is not None else (c.velocity, c.freq_hz)
                row.update(kind=c.kind, V_f=Vf, f_f=ff, q_f=0.5 * rho * Vf ** 2, V_eas=Vf * math.sqrt(rho / FP.RHO0),
                           mode=int(c.branch) + 1, newton=b is not None)
                if b is not None and b.kind == "flutter":
                    bm, hb = matched_boundary(aero, mats, b, M_, dT, why, h_rng)
                    if hb is not None:
                        row["matched_bisection_altitude"] = hb
                    if bm is not None:
                        row.update(matched_altitude=bm.t, matched_V=bm.V, matched_f=bm.freq_hz,
                                   matched_q=bm.q, matched_density=bm.rho, matched_mode=int(c.branch) + 1,
                                   matched_V_eas=bm.V * math.sqrt(bm.rho / FP.RHO0), matched_status="ok")
                    else:
                        row["matched_status"] = why[0] if why else f"no matched altitude in {_range_txt(h_rng)}"
                elif b is not None and b.kind == "divergence":
                    h = _matched_divergence(b.q, M_, dT, h_rng)
                    if h is None:
                        row["matched_status"] = (f"no matched altitude: the divergence dynamic pressure "
                                                 f"{b.q:.1f} Pa is not reached by 0.5 rho (M a)^2 between "
                                                 f"{h_rng[0] / 1000:g} and {h_rng[1] / 1000:g} km (matched_alt_range)")
                    else:
                        a = isa(h, dT)
                        row.update(matched_altitude=h, matched_V=M_ * a.speed_of_sound, matched_f=0.0,
                                   matched_q=b.q, matched_density=a.density, matched_mode=int(c.branch) + 1,
                                   matched_V_eas=M_ * a.speed_of_sound * math.sqrt(a.density / FP.RHO0),
                                   matched_status="ok")
            rows[m].append(row)
            out.log(f"  M = {M_:g}, {m}: " + ("no instability" if c is None else
                    f"{row['kind']} V_f = {row['V_f']:.2f} m/s, f_f = {row['f_f']:.3f} Hz at rho {rho:.5g}; " +
                    (f"matched altitude {row['matched_altitude']:.1f} m (V = {row['matched_V']:.2f} m/s)"
                     if np.isfinite(row["matched_altitude"]) else row["matched_status"])))
    if len(ml) > 1:
        out.progress(len(ml), len(ml), "Mach numbers")
    from .aero_db import boundary_columns, fsi_curves   # aero_method per Mach, flutter speed index (fsi_*)
    boundary_columns(out, v, case, rows)
    for m in methods:
        key = m
        rs = rows[m]
        x = [rw["mach"] for rw in rs]
        clean = [{k: (R._num(y) if isinstance(y, (float, np.floating)) else y) for k, y in rw.items()} for rw in rs]
        meta = {"method": key, "isa_delta_temp": dT, "matched_alt_range": [h_rng[0], h_rng[1]], "rows": clean,
                "note": "V_f, f_f, q_f: boundary at the density of each Mach (mach_densities, else density / "
                        "altitude); matched_*: the matched point V_f = M a(h) on ISA (+ isa_delta_temp), Newton on "
                        "the fixed-Mach altitude path seeded by flaap.flutter.matched_point; one GAF table per Mach "
                        "(gaf_time_s each)"}
        if sweep_mach:
            def recompute(mach):
                local = mach_case(out, case, mach)
                table = R._gaf_table(out, local, keep_cp=False)
                fit = fit_roger(table, int(v.get("nlag", 4))) if m == "p" else None
                point, result, path = _crit_of(m, st, table, fit, rho_s, V, names, v, local)
                if point is None or point.kind not in ("flutter", "divergence"):
                    return None
                refined = refine_point(_aero(m, table, fit), st.matrices(m), path, result, point,
                                       {"tas": point.velocity})
                if refined is None or refined.kind != point.kind:
                    return None
                return dict(mode=int(point.branch)+1, kind=point.kind, V_f=refined.V, f_f=refined.freq_hz)
            mm = _matched_mach(rs, h_s if h_s is not None else altitude_from_density(rho_s), dT,
                               sound=v.get("speed_of_sound"),
                               solve=recompute if v.get("refine_matched_mach") else None, log=out.log)
            meta["matched_mach"] = mm
            if mm:
                out.summary[f"flutter_{key}_matched_mach"] = mm
                out.log(f"  sweep mach ({key}): matched Mach {mm['mach']:.4g} (V = {mm['V_tas']:.2f} m/s) at "
                        f"altitude {mm['altitude']:.0f} m")
        _curves(out, f"machlist_{key}", x, {"V_f": [rw["V_f"] for rw in rs], "f_f": [rw["f_f"] for rw in rs],
                                            "q_f": [rw["q_f"] for rw in rs],
                                            "matched_altitude": [rw["matched_altitude"] for rw in rs],
                                            "matched_V": [rw["matched_V"] for rw in rs],
                                            "matched_f": [rw["matched_f"] for rw in rs], **fsi_curves(rs)},
                f"flutter boundary versus Mach ({key})", "Mach", "V [m/s], f [Hz], q [Pa], altitude [m]", meta)
        plt = R._plt()
        fig, ax = plt.subplots(2, 2, figsize=(10, 7))
        ax[0, 0].plot(x, [rw["V_f"] for rw in rs], "o-", label="at the given density")
        ax[0, 0].plot(x, [rw["matched_V"] for rw in rs], "s--", label="matched")
        ax[0, 0].set_ylabel("V_f [m/s] (TAS)")
        ax[0, 0].legend(fontsize=7)
        ax[0, 1].plot(x, [rw["f_f"] for rw in rs], "o-")
        ax[0, 1].plot(x, [rw["matched_f"] for rw in rs], "s--")
        ax[0, 1].set_ylabel("f_f [Hz]")
        ax[1, 0].plot(x, [rw["q_f"] for rw in rs], "o-")
        ax[1, 0].plot(x, [rw["matched_q"] for rw in rs], "s--")
        ax[1, 0].set_ylabel("q_f [Pa]")
        ax[1, 1].plot(x, [rw["matched_altitude"] for rw in rs], "s--", color="C1")
        ax[1, 1].set_ylabel("matched altitude [m]")
        for a in ax.ravel():
            a.set_xlabel("Mach")
            a.grid(alpha=0.3)
        fig.suptitle(f"Flutter boundary versus Mach ({key})")
        fig.tight_layout()
        out.savefig(fig, f"curves_machlist_{key}.png", f"Flutter boundary versus Mach ({key})")
    return rows


def _matched_mach(rows, h, dT, *, sound=None, solve=None, log=lambda message: None):
    """First fixed-density crossing of Vf(M)-M*a, without bridging mode changes or missing data."""
    from scipy.optimize import brentq
    a = float(sound) if sound is not None else isa(h, dT).speed_of_sound
    if not np.isfinite(a) or a<=0:
        raise ValueError("positive finite sound speed required")
    def key(row):
        return row.get("mode"), row.get("kind")
    def answer(m, f, row, note):
        return dict(mach=R._num(m), V_tas=R._num(m*a), f_hz=R._num(f), altitude=R._num(h),
                    speed_of_sound=a, mode=row.get("mode"), kind=row.get("kind"), note=note)
    class LostBranch(Exception):
        pass

    def eligible(row):
        # Do not promote an upper bound, marginal crossing, or failed refinement.
        return (row.get("kind") in ("flutter", "divergence")
                and (solve is None or row.get("newton", True))
                and row["mach"] != 1.)
    for i, left in enumerate(rows):
        if not eligible(left):
            continue
        lo = left["mach"]
        gl = left["V_f"]-lo*a
        if not np.isfinite([gl,left["f_f"]]).all():
            continue
        if abs(gl)<1.e-10:
            return answer(lo,left["f_f"],left,"matched at a sampled Mach")
        if i+1==len(rows):
            continue
        right = rows[i+1]
        if not eligible(right):
            continue
        hi = right["mach"]
        gr = right["V_f"]-hi*a
        if not np.isfinite([gr,right["f_f"]]).all() or gl*gr>=0:
            continue
        if key(left)!=key(right) or lo<1.<=hi:
            log(f"  sweep mach: unmatched bracket {lo:g} to {hi:g}, branch, kind or flight regime changed")
            continue
        if solve is None:
            frac = gl/(gl-gr)
            f = left["f_f"]+frac*(right["f_f"]-left["f_f"])
            return answer(lo+frac*(hi-lo),f,left,"linear interpolation within one mode and flight regime")
        cache = {lo:left,hi:right}
        def mismatch(x):
            if x not in cache:
                cache[x] = solve(x)
            r = cache[x]
            if (r is None or key(r)!=key(left) or not r.get("newton", True)
                    or not np.isfinite([r["V_f"],r["f_f"]]).all()):
                raise LostBranch
            return r["V_f"]-x*a
        try:
            mach = brentq(mismatch,lo,hi,xtol=1.e-8,maxiter=40)
            error = mismatch(mach)
            if abs(error)>1.e-3:
                raise LostBranch
        except LostBranch:
            log(f"  sweep mach: no continuous same-mode boundary confirmed over {lo:g} to {hi:g}")
            continue
        return dict(answer(mach,cache[mach]["f_f"],left,"GAF recomputed at intermediate Mach numbers"),
                    speed_residual_m_s=error, new_tables=len(cache)-2, bracket=[lo,hi])
    return None


# ----------------------------------------------------------------------------------------------------------
# the route
# ----------------------------------------------------------------------------------------------------------
def route_flutter_ext(out, v, base):
    tab = None
    if mass_keys(v):                       # store on one side of a half model: both symmetries as one case
        from .flutter_asym import build
        case, tab = build(out, v, base)
        n0 = case.modal.nmodes
        case, nums, n_all = select_modes(case, v, out.log)
        if len(nums) < n0:
            tab = tab.subset([i - 1 for i in nums])
    else:
        case = build_case(v, base)
        case, nums, n_all = select_modes(case, v, out.log)
    sw = str(v.get("sweep", "speed")).lower()
    if sw == "mach" and "mach_list" in v:
        ml0 = _floats(v["mach_list"])
        if ml0 and min(abs(x - case.mach) for x in ml0) > 1e-12:
            # sweep mach builds one table per mach_list entry; a table at the base mach (not in the list) would be
            # used only for the base speed sweep, so that sweep is run at the first list Mach and its table reused
            out.log(f"sweep mach: mach {case.mach:g} is not in mach_list; the speed sweep, cp.txt and gaf_table.npz "
                    f"are at the first mach_list entry M = {ml0[0]:g} (its table is reused, no extra GAF table)")
            from .aero_db import mach_case
            case = mach_case(out, case, ml0[0])
    R.write_modes(out, case)
    R.write_aero_mesh(out, case)
    if tab is None:
        tab = R.gaf_table(out, case)
    from ..aero.gaf_io import save_table_npz
    from .aero_db import table_metadata
    save_table_npz(out.dir / "gaf_table.npz", tab, case.values.get("aero_method"), metadata=table_metadata(case, tab))
    out.file("gaf_table.npz", "gaf", "GAF table (numpy)")
    R.write_cp(out, tab)
    st = structure(case, v, nums, n_all, out.log)
    sw = str(v.get("sweep", "speed")).lower()
    methods = _methods(v)
    names = list(case.names)
    path = flight_path(v, case if sw != "mach" else case)
    if sw == "mach":                       # FIXHATM: the speed sweep at the altitude + the boundary per Mach
        path = flight_path({**v, "sweep": "speed"}, case)
    out.summary["density"] = float(path.rho.max()) if path.kind != "speed" else path.rho_speed
    out.summary["sweep"] = sw
    out.summary["modes_in_use"] = nums
    if case.extra.get("hinge"):
        out.summary["hinge_dof"] = {h["name"]: {k: R._num(h[k]) for k in ("I_h", "S_h", "K_h", "f_hz", "zeta")}
                                    for h in case.extra["hinge"]}
    if path.kind != "speed":
        out.log(f"sweep {path.kind}: {path.V.size} points, TAS {path.V.min():.2f}..{path.V.max():.2f} m/s, density "
                f"{path.rho.min():.5g}..{path.rho.max():.5g} kg/m^3 at the aero Mach {case.mach:g}")
    want_part = v.get("participation", True) is not False
    levels = _floats(v["damping_levels"]) if "damping_levels" in v else list(DEFAULT_LEVELS)
    vkeys = variation_keys(v)
    rfa = None
    if "p" in methods:
        rfa = R._system(case, tab, out=out, flutter_p=True).rfa
    r = None
    n_done = 0
    for m in methods:
        if len(methods) > 1:
            out.progress(n_done, len(methods), "flutter methods")
        n_done += 1
        key = m
        t0 = time.perf_counter()
        aero = _aero(m, tab, rfa)
        mats = st.matrices(m)
        r, extras = solve_path(m, st, tab, rfa, path, names, v, case)
        if m == "p" and path.kind == "speed":       # RFA quality gate (as the standard route)
            rfa_artefact_check(out, r, case, tab, path.rho_speed, rfa=rfa, mats=mats)
        if m == "k" and (np.any(st.C0 != 0) or (st.scalar and np.any(st.values != 0))):
            r.diagnostics.append("K-method uses zero physical structural damping: the configured viscous "
                                 "damping is not included in this method. Use PK or p to evaluate it; "
                                 "do not compare this zero-damping boundary with a damped PK/p boundary")
        if m == "k" and not st.scalar and st.kind == "viscous" and np.any(st.values != 0):
            r.diagnostics.append("K-method: the viscous zeta of mode_damping / damping_table enters as the "
                                 "equivalent structural g = 2 zeta")
        out.log(f"{m}: {time.perf_counter() - t0:.1f} s ({path.kind} sweep)")
        case.extra["flutter_C"], case.extra["flutter_Kh"] = mats[2], mats[3]
        c = r.critical()
        b = None
        if c is not None:
            ic = r.points.index(c)
            b = refine_point(aero, mats, path, r, c, extras[ic])
        bcols = _bnd_columns(b, path, v, case) if b is not None else None
        # per-point columns and participation
        pts_extra = [{k: R._num(x) for k, x in e.items()} for e in extras]
        crit_part = None

        def hook(modes, pts, mats=mats):
            for mm in modes:
                P = FP.participation(mats[0], mm["_q"])
                mm["amplitude"], mm["phase_deg"], mm["factor"] = (R.jlist(P["amplitude"], 6),
                                                                  R.jlist(P["phase_deg"], 6), R.jlist(P["factor"], 6))
                lab = mm["names"]
                pts[mm["point"]]["pair"] = "+".join(lab[i] if i < len(lab) else str(i + 1) for i in P["pair"])
        summ = {}
        if c is not None:
            ex = extras[r.points.index(c)]
            for k in ("eas", "q", "altitude", "mach"):
                if k in ex:
                    summ[k] = R._num(ex[k])
            if b is not None:
                crit_part = participation_dict(mats[0], b.vector, names, nums)
                summ["pair"] = crit_part["pair"]
        data = {"sweep": sw if sw != "mach" else "speed"}
        if path.kind != "speed":
            data["path"] = {"t": R.jlist(path.tp), **{k: R.jlist(x) for k, x in path.columns.items()}}
            # one header density would be that of an arbitrary point (the first) of a path whose density varies
            data["density"] = None
            data["density_range"] = [R._num(path.rho.min()), R._num(path.rho.max())]
            r.density_range = (float(path.rho.min()), float(path.rho.max()))
        R.write_flutter(out, r, case, tab=tab, extra={"points": pts_extra, "data": data,
                                                      "modes_hook": hook if want_part else None,
                                                      "summary": summ})
        title = r.method
        if b is not None:
            out.summary[f"flutter_{key}_boundary"] = boundary_summary(b, bcols, nums, names)
            out.log(f"  Newton boundary ({key}): {b.kind} V = {b.V:.4f} m/s (EAS {bcols['eas']:.3f}), f = "
                    f"{b.freq_hz:.4f} Hz, q = {bcols['q']:.6g} Pa, rho = {b.rho:.5g}, altitude "
                    f"{bcols['altitude']:.1f} m, {b.iterations} iterations (flutter_{key}_boundary.V_tas)")
            if c is not None and c.velocity > 0:
                out.log(f"  ({key}) the sweep crossing {c.velocity:.4f} m/s is the reported {c.kind} speed "
                        f"(flutter_{key}.velocity); Newton boundary difference {100 * (b.V / c.velocity - 1):+.3f} %")
            if want_part and crit_part is not None:
                out.summary[f"flutter_{key}_participation"] = crit_part
                out.log("  participation: " + ", ".join(f"{n} {f_:.3f}" for n, f_ in zip(crit_part["modes"],
                                                                                         crit_part["factor"]))
                        + f" (coupling {crit_part['pair']})")
        elif c is not None:
            out.log(f"  ({key}) no Newton boundary accepted for the {c.kind} point; the sweep crossing is reported")
        if path.kind != "speed" and v.get("plots", True):
            plot_path(out, key, title, r, path)
        write_readoff(out, key, title, r, path, levels, st)
        if "design_speed" in v and c is not None and c.kind in ("flutter", "divergence", "weak-crossing",
                                                                 "unstable-at-start"):
            vf_eas = bcols["eas"] if b is not None else extras[r.points.index(c)].get(
                "eas", c.velocity * math.sqrt(c.density / FP.RHO0))
            chk = flutter_margin_check(float(vf_eas), float(v["design_speed"]), float(v.get("margin_factor", 1.15)))
            out.summary[f"flutter_{key}_margin"] = {k: (R._num(x) if not isinstance(x, (bool, np.bool_)) else bool(x))
                                                   for k, x in chk.items()}
            out.summary[f"flutter_{key}_margin"]["note"] = "V_flutter and required are EAS [m/s]; margin = V_f/V_D - 1"
            out.log(f"  margin ({key}): V_f,EAS {vf_eas:.2f} m/s vs {chk['required']:.2f} m/s required -> "
                    f"{'compliant' if chk['compliant'] else 'NOT compliant'}")
        elif "design_speed" in v:
            out.summary[f"flutter_{key}_margin"] = {"compliant": True, "note": "no instability in the analysed range"}
        vlist = []
        if vkeys:
            for k in vkeys:
                vlist.append(FP.variation_param(variation_tokens(v[k]), st, path.rho_speed, case.modal,
                                                mode_numbers=nums))
        if v.get("sensitivity") is True:
            if b is None:
                out.log(f"  sensitivity ({key}): no converged Newton boundary; skipped")
            else:
                run_sensitivity(out, key, title, m, st, aero, tab, rfa, b, path.rho_speed, names,
                                [p for p, _, _ in vlist], v, case, path.V)
        if vlist:
            run_variations(out, key, title, m, st, aero, tab, rfa, b, c, path.rho_speed, names, vlist, v, case,
                           path.V)
    if len(methods) > 1:
        out.progress(len(methods), len(methods), "flutter methods")
    if "mach_list" in v:
        run_mach_list(out, v, case, st, methods, names, sweep_mach=(sw == "mach"), tab0=tab)
    R._flutter_divergence(out, case, tab, float(path.rho.max()),
                          r.V if (v["mode"] == "k" and path.kind == "speed") else path.V)
    if v.get("plots", True):
        out.stage("Figures")
        R.plot_modes(out, case)
        R.plot_cp(out, case, tab)
