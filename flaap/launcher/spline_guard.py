"""Spline plan guard: one planar spline must not cover lifting surfaces that lie in different planes.

:func:`resolve_spline_plan` is applied by :func:`flaap.launcher.builder.build_case` to the spline plan
(``Case.extra["spline_plan"]``) before the mode shapes are splined, so every route that uses the plan (flutter,
gust, trim, ASE, transient, UVLM, TSD, maneuver, :mod:`flaap.margin`, :mod:`flaap.nodal_loads`) gets the same
decision.  The plane test is :func:`flaap.structures.spline3d.plane_spread` with ``PLANE_TOL_DEG`` (1 deg), the
same definition the nodal-load transfer uses.

* ``global`` plan with a planar kind (ips, tps, rbf, ...) over boxes whose planes differ by more than 1 deg
  (wing + fin, winglet, T-tail, V-tail, dihedral break): switched to one spline per lifting surface on the nodes
  of its own panel (``spline_scope surface``, notice CFG-SPLINE-001) when every surface has at least 4 structural
  nodes on its panel; otherwise, or when ``spline_scope global`` was given explicitly, a ValueError
  (CFG-SPLINE-002) asks for ``spline volume`` (3-D spline, no plane) or ``spline_scope surface`` / a larger
  ``spline_tol``.  Coplanar and parallel-plane cases (a wing and a tailplane at another height) keep the plan.
* ``beam`` plan (stick model) on boxes that are not all flat (dihedral, fins, winglets) or on several surfaces
  whose spanwise ranges overlap (wing + tailplane sticks): switched to ``beam_surface``, a beam spline per lifting
  surface along the line of its own nodes in the surface plane
  (:func:`flaap.structures.spline.line_beam_spline`, notice CFG-SPLINE-003).  A single flat surface, or flat
  surfaces side by side (a cranked wing split at the crank), keep the global beam spline.
* ``volume`` (any scope) needs no plane and is kept.
"""
from __future__ import annotations

import numpy as np

from ..structures.spline3d import PLANE_TOL_DEG, plane_spread

PLANAR_KINDS = ("ips", "fps", "tps", "rbf", "multiquadric", "inverse_multiquadric", "gaussian")


def surface_planes(mesh) -> list[tuple[str, float]]:
    """(surface name, dihedral of its box plane [deg]) for each lifting surface of the mesh."""
    out = []
    sid = getattr(mesh, "surface_id", None)
    for k, sf in enumerate(getattr(mesh, "surfaces", None) or []):
        bm = sid == k
        if bm.any():
            out.append((str(getattr(sf, "name", k)), float(np.degrees(np.median(mesh.gamma[bm])))))
    return out


def _planes_text(mesh) -> str:
    # the angle of the plane, without its sense: a left wing drawn from its root is 0 deg, not 180
    return ", ".join(f"{n} {(g + 89.999) % 180.0 - 89.999 + 0.0:.1f} deg" for n, g in surface_planes(mesh))


def _notice(code: str, msg: str, log):
    from ..notices import warn
    log(f"  note {code}: {msg}")
    warn(f"{code}: {msg}", notice=True)


def beam_needs_surfaces(mesh, free=None) -> str | None:
    """Why one global beam spline (beam line along y, flat boxes) cannot cover ``mesh``, or None.  ``free``: mask of
    the boxes the spline moves (not those of ``attachN`` surfaces)."""
    if free is None:
        free = np.ones(mesh.n, bool)
    spread = plane_spread(mesh, free, gam=0.0)
    if spread > PLANE_TOL_DEG:
        return f"the box planes are up to {spread:.1f} deg off the horizontal ({_planes_text(mesh)})"
    surfs = getattr(mesh, "surfaces", None) or []
    if len(surfs) < 2:
        return None
    rng = []
    for k in range(len(surfs)):
        bm = (mesh.surface_id == k) & free
        if bm.any():
            y = mesh.colloc[bm, 1]
            rng.append((float(y.min()), float(y.max()), surfs[k].name))
    span = max((b - a for a, b, _ in rng), default=0.0)
    for i in range(len(rng)):
        for j in range(i + 1, len(rng)):
            ov = min(rng[i][1], rng[j][1]) - max(rng[i][0], rng[j][0])
            if ov > 1e-6 * max(span, 1e-12):
                return (f"surfaces {rng[i][2]!r} and {rng[j][2]!r} overlap in span "
                        "(one beam line along y would mix their nodes)")
    return None


def resolve_spline_plan(plan, mesh, modal, v: dict, log=print):
    """The spline plan to use for ``mesh`` (see the module docstring); ``plan`` = (how, kind, sets)."""
    how, kind, sets = plan
    from .builder import splined_boxes
    free = splined_boxes(mesh, v)                             # attachN surfaces need no spline plane or nodes
    if how == "global" and kind in PLANAR_KINDS:
        spread = plane_spread(mesh, free)
        if spread <= PLANE_TOL_DEG:
            return plan
        planes = _planes_text(mesh)
        from ..errors import InputError
        from . import words_spec as _W
        fix = ("set 'spline volume' (3-D spline, no plane) or 'spline_scope surface' (one planar spline per "
               "lifting surface on the nodes of its own panel)")
        if v.get("spline_scope") == "global":
            raise InputError(
                f"{_W.label('spline_scope')} is global with a planar spline over lifting surfaces in different "
                f"planes ({planes}; spread {spread:.1f} deg, more than {PLANE_TOL_DEG:g} deg): the fin and canted "
                f"boxes would get the in-plane field of the main plane. Choose one spline per surface, or the "
                f"3-D spline for {_W.label('spline')} (CFG-SPLINE-002).",
                field_name="spline_scope", hint="spline_scope surface   # or: spline volume", caused_by="CFG-SPLINE-002")
        surfs = getattr(mesh, "surfaces", None) or []
        from .builder import panel_node_mask
        tol = float(v.get("spline_tol", 0.15))
        short = [sf.name for k, sf in enumerate(surfs)
                 if (free is None or free[mesh.surface_id == k].any())
                 and not (getattr(sf, "struct_nodes", None) is not None and len(sf.struct_nodes) >= 4)
                 and int(panel_node_mask(sf, modal.nodes, tol)[0].sum()) < 4]
        if len(surfs) < 2 or short:
            if short:
                names = ", ".join(short)
                raise InputError(
                    f"A planar spline cannot cover lifting surfaces in different planes ({planes}; spread "
                    f"{spread:.1f} deg), and surface {names} has fewer than 4 structural nodes close "
                    f"enough to its panel ({_W.label('spline_tol')} = {tol:g} of the chord). Raise {_W.label('spline_tol')} or choose the "
                    f"3-D spline for {_W.label('spline')} (CFG-SPLINE-002).",
                    field_name="spline_tol", hint="spline_tol 0.3   # or: spline volume", caused_by="CFG-SPLINE-002")
            raise InputError(
                f"A planar spline cannot cover lifting surfaces in different planes ({planes}; spread "
                f"{spread:.1f} deg) and the mesh has no separate surfaces. Choose the 3-D spline for "
                f"{_W.label('spline')} (CFG-SPLINE-002).",
                field_name="spline", hint="spline volume", caused_by="CFG-SPLINE-002")
        _notice("CFG-SPLINE-001", f"the lifting surfaces lie in different planes ({planes}; spread {spread:.1f} "
                f"deg > {PLANE_TOL_DEG:g} deg): one planar '{kind}' spline per surface on the nodes of its own "
                "panel (spline_scope surface) instead of one global spline; 'spline volume' gives a 3-D spline",
                log)
        return ("surface", kind, sets)
    if how == "beam":
        why = beam_needs_surfaces(mesh, free)
        if why:
            _notice("CFG-SPLINE-003", f"beam spline: {why}; one beam spline per lifting surface along the line of "
                    "its own nodes in the surface plane (beam_surface)", log)
            return ("beam_surface", kind, sets)
    return plan


def beam_surface_spline(mesh, nodes, tol: float = 0.15, free=None, leave=()):
    """Beam spline per lifting surface: :func:`flaap.structures.spline.line_beam_spline` in the plane of the
    surface's boxes on the structural nodes of its panel (:func:`flaap.launcher.builder.panel_node_mask`).
    Boxes outside ``free`` (``attachN`` surfaces) are left at zero; the nodes ``leave`` are not used."""
    from ..structures.spline import SplineOperator, line_beam_spline
    from .builder import panel_node_mask
    nodes = np.asarray(nodes, float)
    surfs = getattr(mesh, "surfaces", None) or []
    if not surfs:
        return line_beam_spline(mesh, nodes)
    Hs = [np.zeros((mesh.n, 6 * nodes.shape[0])) for _ in range(3)]
    for k, sf in enumerate(surfs):
        bm = mesh.surface_id == k
        if not bm.any() or (free is not None and not free[bm].any()):
            continue
        own = getattr(sf, "struct_nodes", None)
        if len(surfs) == 1:
            mask = np.ones(nodes.shape[0], bool)              # one surface: the whole stick
        elif own is not None and len(own) >= 2:
            mask = np.zeros(nodes.shape[0], bool)
            mask[np.asarray(own, int)] = True
        else:
            mask = panel_node_mask(sf, nodes, tol)[0]
        mask[list(leave)] = False
        if mask.sum() < 2:
            from ..errors import InputError
            from . import words_spec as _W
            raise InputError(
                f"Surface {sf.name} has {int(mask.sum())} structural node(s) of the stick model close "
                f"enough to its plane ({_W.label('spline_tol')} = {tol:g} of the chord); the beam spline needs at least 2. Raise "
                f"{_W.label('spline_tol')} or choose the 3-D spline for {_W.label('spline')}.",
                field_name="spline_tol", hint="spline_tol 0.3   # or: spline volume")
        op = line_beam_spline(mesh, nodes, bm, mask)
        for H, Ho in zip(Hs, (op.h_colloc, op.hx_colloc, op.h_force)):
            H[bm] = Ho[bm]
    return SplineOperator(*Hs)


def volume_subset(modal, extra: dict, max_nodes: int = 600, log=print):
    """(nodes, DOF vectors) for the global volume spline: every node of a model with at most ``max_nodes`` nodes
    (as the planar global spline), else a 3-D uniform subset of about ``max_nodes`` nodes plus a few clamped
    nodes (``spline_exclude``); the planform (x, y) subset of the planar spline would drop a fin above the wing."""
    from .builder import _thin3d
    nodes = np.asarray(modal.nodes, float)
    n = nodes.shape[0]
    keep = np.ones(n, bool)
    keep[np.asarray((extra or {}).get("spline_leave", ()), int)] = False       # grids kept for a key only
    if n <= max_nodes:
        return (nodes, modal.dof_vectors()) if keep.all() else (
            nodes[keep], modal.shapes[keep].reshape(-1, modal.shapes.shape[2]))
    exc = (extra or {}).get("spline_exclude")
    exc = None if exc is None else np.asarray(exc)
    if exc is not None and exc.size:
        keep[exc] = False
    idx = np.where(keep)[0]
    sel = np.zeros(n, bool)
    sel[idx[_thin3d(nodes[idx], max_nodes)]] = True
    if exc is not None and exc.size:
        sel[exc[::max(1, len(exc) // 8)]] = True                  # a few clamped nodes (u = 0)
    log(f"  spline: {int(sel.sum())} of {n} structural nodes (3-D subset for the volume spline)")
    return nodes[sel], modal.shapes[sel].reshape(-1, modal.shapes.shape[2])
