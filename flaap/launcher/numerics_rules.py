"""Preflight rules on the numerics of the GAF table: the reduced-frequency list (CFG-KLIST-00x) and the
doublet-lattice box mesh of ``surfaceN`` planforms (CFG-MESH-00x, :mod:`flaap.aero.mesh_check`).

Preset / structure-derived planforms are checked when the case is built (builder.build_case: the run log
and the results' warnings / notices list them)."""
from __future__ import annotations

import math

from .diagnostics import Severity

KLIST_FIRST = 0.01      # k_list without a k at or below this: warning (divergence / RFA / low-k roots)
# routes whose GAF table feeds flutter / divergence / RFA (aero tabulates only: no k-range rule)
_KLIST_ROUTES = ("flutter", "gust", "ase", "freeplay", "tsd", "uvlm", "maneuver", "trim")
# unsteady DLM-family routes; static ones (trim, aero steady) check the box aspect ratio only
_UNSTEADY = ("flutter", "gust", "ase", "freeplay", "aero", "maneuver")


def _floats(x):
    xs = x if isinstance(x, (list, tuple)) else [x]
    try:
        return [float(v) for v in xs]
    except (TypeError, ValueError):
        return None


def _reads(model, mode, key):
    from .specs import ROUTES
    spec = ROUTES.get(model)
    if spec is None or key not in spec.known_keys:
        return False
    used = spec.mode_keys.get(key)
    return used is None or mode in used


def numerics_rules(pc, vals, rep):
    model, mode = vals.get("model"), vals.get("mode")
    _klist_rules(pc, vals, rep, model, mode)
    _mesh_rules(pc, vals, rep, model, mode)
    _wake_rules(pc, vals, rep, model, mode)
    _rfa_rules(pc, vals, rep)


def _rfa_rules(pc, vals, rep):
    """nlag_gust: 'auto' or an integer 1..40 (CFG-RFA-001)."""
    if "nlag_gust" not in pc.values:
        return
    x = str(pc.values["nlag_gust"]).strip().lower()
    ok = x == "auto" or (x.isdigit() and 1 <= int(x) <= 40)
    if not ok:
        rep.add("CFG-RFA-001", Severity.ERROR, f"nlag_gust must be 'auto' or an integer 1..40, not {x!r}.",
                field_name="nlag_gust", location=pc.location("nlag_gust"), hint="nlag_gust auto")


def _klist_rules(pc, vals, rep, model, mode):
    if "k_list" not in pc.values or not _reads(model, mode, "k_list") or vals.get("gaf_file"):
        return
    ks = _floats(pc.values["k_list"])
    if ks is None or not ks:
        return                                    # type errors are reported by the type check
    loc = pc.location("k_list")
    srt = sorted(ks)
    rep_tol = 1e-12 * max(1.0, max(abs(k) for k in ks))
    dup = sorted({b for a, b in zip(srt, srt[1:]) if b - a <= rep_tol})
    if any(k < 0 for k in ks) or dup or not all(math.isfinite(k) for k in ks):
        rep.add("CFG-KLIST-001", Severity.ERROR,
                "k_list must hold distinct, finite reduced frequencies >= 0"
                + (f" (repeated: {', '.join(f'{k:g}' for k in dup)})" if dup else "")
                + (" (negative values)" if any(k < 0 for k in ks) else "") + ".",
                field_name="k_list", location=loc, hint="k_list 0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0")
        return
    if srt != ks:
        rep.add("CFG-KLIST-003", Severity.NOTICE, "k_list is not ascending; it is sorted.",
                field_name="k_list", location=loc)
    if model in _KLIST_ROUTES and srt[0] > KLIST_FIRST:
        rep.add("CFG-KLIST-002", Severity.WARNING,
                f"k_list starts at k = {srt[0]:g} > {KLIST_FIRST:g}: GAFs below it are extrapolated (the real part "
                "sets the static divergence and low-frequency / rigid-body roots, the RFA's k = 0 constraint and "
                "lags are fitted without it).", field_name="k_list", location=loc,
                hint=f"start k_list at 0.0 (e.g. k_list 0.0, {srt[0]:g}, ...)", promote_in_strict=True)


def _wake_rules(pc, vals, rep, model, mode):
    """CFG-MESH-005: control points of a surfaceN close to a trailing line of a surface in front of it that
    ``align_wakes`` leaves there (no, or a span_spacingN row); the load of that surface does not converge."""
    from .builder import WAKE_METHODS, checked_surfaces
    rows = {str(r[0]): k for k, r in vals.items() if k.startswith("surface") and k[7:].isdigit() and isinstance(r, list) and r}
    if (len(rows) < 2 or model in ("modal", "tsd") or mode == "heating" or "aero_deck" in vals or vals.get("gaf_file")
            or str(vals.get("aero_method", "auto")).lower() not in WAKE_METHODS):
        return
    try:
        from ..aero.wake_check import near_wake_boxes
        from ..geometry import build_mesh
        hits = near_wake_boxes(build_mesh(checked_surfaces(vals), vals.get("symmetry", "none")))
    except Exception:            # malformed surfaceN keys are reported by their own rules
        return
    off = str(vals.get("align_wakes", "auto")).lower() in ("no", "false")
    for h in hits:
        key = rows.get(h["to"], "align_wakes")
        rep.add("CFG-MESH-005", Severity.WARNING,
                f"{h['to']} lies in the wake of {h['from']}: {h['boxes']} of its boxes have a trailing vortex of "
                f"{h['from']} at {100 * h['min_ratio']:.0f} % of the box width from the middle. The load of {h['to']} then "
                "depends on the box counts and can even change sign.", field_name=key, location=pc.location(key),
                hint="align_wakes auto   # puts the box edges on the wake lines" if off else
                f"let FLAAP divide {h['to']} (leave out its span_spacing row), or put its divisions on the box edges of {h['from']}",
                promote_in_strict=True)


def _mesh_rules(pc, vals, rep, model, mode):
    """DLM / zona6 boxes of surfaceN planforms against the chordwise-wavelength, aspect-ratio and moment
    rules of :func:`flaap.aero.mesh_check.dlm_mesh_checks`, and coplanar strip-edge alignment."""
    am = str(vals.get("aero_method", "auto")).lower()
    m = vals.get("mach", 0.0)
    if am not in ("auto", "dlm", "zona6") or not isinstance(m, (int, float)) or m >= 1.0 or vals.get("gaf_file"):
        return
    if model not in _UNSTEADY + ("trim",) or not any(k.startswith("surface") and k[7:].isdigit() for k in vals):
        return
    try:
        from ..aero.mesh_check import dlm_mesh_checks
        from ..geometry import build_mesh
        from .builder import auto_bref, checked_surfaces, k_values
        surfs = checked_surfaces(vals)
        mesh = build_mesh(surfs, vals.get("symmetry", "none"))
        bref = float(vals["bref"]) if "bref" in vals else auto_bref(surfs)[0]
        steady = model == "trim" or (model == "aero" and mode == "steady")
        kmax = None if steady else float(max(k_values(vals)))
        notes = dlm_mesh_checks(mesh, kmax, bref)
    except Exception:            # malformed surfaceN / k keys are reported by their own rules
        return
    sev = {"warning": Severity.WARNING, "notice": Severity.NOTICE}
    keys = {sf.name: f"surface{i}" for i, sf in zip(sorted(int(k[7:]) for k in vals
                                                           if k.startswith("surface") and k[7:].isdigit()), surfs)}
    for level, code, msg, sname in notes:
        key = keys.get(sname, "aero_method")
        rep.add(code, sev[level], msg, field_name=key, location=pc.location(key),
                promote_in_strict=level == "warning")
