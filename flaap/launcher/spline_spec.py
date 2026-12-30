"""Preflight rules of the spline plan for ``surfaceN`` planforms in different planes (CFG-SPLINE-00x).

The same decision is made when the case is built (:func:`flaap.launcher.spline_guard.resolve_spline_plan`, which
also covers planforms generated from the structure); here it is reported by ``--check`` before the run:

* CFG-SPLINE-001 (notice): a planar spline (ips / tps / rbf) without ``spline_scope`` over surfaces whose box
  planes differ by more than 1 deg: one spline per surface is used (``spline_scope surface``);
* CFG-SPLINE-002 (error): the same with ``spline_scope global`` given explicitly;
* CFG-SPLINE-003 (notice): a beam spline (``spline beam``, or the Goland default) on non-flat boxes or on
  surfaces overlapping in span: one beam spline per surface along its own node line.

CFG-SPLINE-004 (notice, run only: it needs the finite element model): a flap or aileron on a hinge line gets its own
spline (:mod:`flaap.launcher.spline_parts`).
"""
from __future__ import annotations

from .diagnostics import Severity

_BEAM_DEFAULT = ("goland", "goland_ctrl", "beam")


def spline_rules(pc, vals, rep):
    if not any(k.startswith("surface") and k[7:].isdigit() for k in vals):
        return
    if vals.get("gaf_file") or vals.get("aero_deck") or str(vals.get("model", "")) == "modal":
        return
    from .numerics_rules import _reads
    if not _reads(vals.get("model"), vals.get("mode"), "spline"):
        return                                     # the route / mode does not spline mode shapes
    kind = str(vals.get("spline", "auto")).lower()
    if kind == "auto":
        kind = "beam" if str(vals.get("structure", "goland")) in _BEAM_DEFAULT else "ips"
    if kind in ("volume",):
        return
    try:
        from ..geometry import build_mesh
        from ..structures.spline3d import PLANE_TOL_DEG, plane_spread
        from .builder import splined_boxes, surfaces_from_values
        from .spline_guard import beam_needs_surfaces, surface_planes
        mesh = build_mesh(surfaces_from_values(vals), vals.get("symmetry", "none"))
        free = splined_boxes(mesh, vals)                     # attachN surfaces need no spline
    except Exception:            # malformed surfaceN keys are reported by their own rules
        return
    planes = ", ".join(f"{n} {g:.1f} deg" for n, g in surface_planes(mesh))
    if kind == "beam":
        why = beam_needs_surfaces(mesh, free)
        if why:
            rep.add("CFG-SPLINE-003", Severity.NOTICE,
                    f"beam spline: {why}; one beam spline per lifting surface along the line of its own nodes "
                    "in the surface plane is used.", field_name="spline", location=pc.location("spline"),
                    hint="spline volume (3-D spline with the nodal rotations) is the alternative")
        return
    spread = plane_spread(mesh, free)
    if spread <= PLANE_TOL_DEG:
        return
    scope = vals.get("spline_scope")
    if scope == "global":
        rep.add("CFG-SPLINE-002", Severity.ERROR,
                f"spline_scope global with a planar '{kind}' spline over lifting surfaces in different planes "
                f"({planes}; spread {spread:.1f} deg > {PLANE_TOL_DEG:g} deg): the canted / vertical boxes would get "
                "the in-plane field of the main plane.", field_name="spline_scope",
                location=pc.location("spline_scope"), hint="spline volume, or spline_scope surface")
    elif scope is None:
        rep.add("CFG-SPLINE-001", Severity.NOTICE,
                f"lifting surfaces in different planes ({planes}; spread {spread:.1f} deg > {PLANE_TOL_DEG:g} deg): "
                f"one planar '{kind}' spline per surface on the nodes of its own panel is used (spline_scope "
                "surface).", field_name="spline", location=pc.location("spline"),
                hint="spline volume gives one 3-D spline over all surfaces")
