"""Transfer flat-half-wing TSD loads; opt-in local nonlinear mean-flow increment.  Regions: :mod:`.tsd_region`."""
from __future__ import annotations

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .tsd import TSDSolver, tsd_gaf_table
from .gaf import gust_origin
from .tsd_region import gust_component, region
from ..geometry import _spacing


def coordinates(surface, x, y):
    x, y = np.broadcast_arrays(x, y)
    if hasattr(surface, "breaks"):                       # joined panels: piecewise linear edges
        yb, xb, cb = surface.breaks.T
        return np.stack(((y - yb[0]) / (yb[-1] - yb[0]),
                         (x - np.interp(y, yb, xb)) / np.interp(y, yb, cb)), axis=-1)
    eta = (y - surface.root_le[1]) / (surface.tip_le[1] - surface.root_le[1])
    le = surface.root_le[0] + eta * (surface.tip_le[0] - surface.root_le[0])
    chord = surface.root_chord + eta * (surface.tip_chord - surface.root_chord)
    with np.errstate(divide="ignore", invalid="ignore"):  # zero chord where the edges beyond a tapered tip meet
        return np.stack((eta, (x-le)/chord), axis=-1)


def panel_modes(mesh, modes, index):
    """Sample actual normal motion and slope on the local wing (coordinates of the region). Hinge breaks stay
    discontinuous."""
    reg = region(mesh, index)
    parts = [_panel_modes(mesh, modes, i, panel) for i, panel in zip(reg.ids, reg.panels)]
    if len(parts) == 1:
        return parts[0]
    kinks = reg.kinks

    def make(j):
        def mode(x, y):
            x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
            at = np.searchsorted(kinks, y + 1e-9 * max(1.0, abs(kinks[-1])))      # panel of every point
            h, slope = np.empty(x.shape), np.empty(x.shape)
            for p, part in enumerate(parts):
                on = at == p
                if on.any():
                    h[on], slope[on] = part[j](x[on], y[on])
            return h, slope
        return mode
    return [make(j) for j in range(len(parts[0]))]


def _panel_modes(mesh, modes, index, surface):
    mask = mesh.surface_id == index
    ns, nc = surface.nspan, surface.nchord
    if min(ns, nc) < 2 or mask.sum() != ns * nc:
        raise ValueError("TSD increment needs a structured wing with at least 2 strips and 2 chord panels")
    se, ce = _spacing(ns, surface.span_spacing), _spacing(nc, surface.chord_spacing)
    grid = ((se[:-1]+se[1:])/2, .25*ce[:-1]+.75*ce[1:])
    vals = np.stack((modes.h_c[mask], modes.hx_c[mask]), axis=-1)
    interp = RegularGridInterpolator(grid, vals.reshape(ns, nc, -1, 2), bounds_error=False, fill_value=None)
    cache = {}

    def make(j):
        def mode(x, y):
            pos = coordinates(surface, x, y)
            key = (pos.shape, pos.tobytes())
            if key not in cache:
                if len(cache) >= 4:
                    cache.clear()
                cache[key] = interp(pos)
            h, slope = np.moveaxis(cache[key][..., j, :], -1, 0)
            # If the column is an exact control rotation, preserve its assigned box gain.
            if modes.names[j] in mesh.control:
                ii = np.clip(np.searchsorted(se, pos[..., 0])-1, 0, ns-1)
                jj = np.clip(np.searchsorted(ce, pos[..., 1])-1, 0, nc-1)
                ix = ii * nc + jj
                slope = vals[ix, j, 1]
                h = vals[ix, j, 0] + slope * (np.asarray(x) - mesh.colloc[mask, 0][ix])
            return h, slope
        return mode
    return [make(j) for j in range(vals.shape[1])]


def project(tab, mesh, modes, index=0, *, enforce_work=True):
    """Least area-weighted pressure change preserving total force, two first moments and modal work.
    ``index`` None: the TSD wing is made of every surface of the mesh (joined panels); see :func:`region`."""
    if index is None:
        mask, s = np.ones(mesh.n, bool), tab.tsd_solver.surface
        xy = mesh.force_point[mask, :2]
    else:
        reg = region(mesh, index)
        mask, s = reg.mask, reg.surface
        xy = reg.frame.local(mesh.force_point[mask])[:, :2]
    area = mesh.area[mask]
    grid = tab.tsd_solver
    nodes = coordinates(s, *xy.T)
    data = np.concatenate((tab.cp, tab.cpg[..., None]), axis=-1)
    field = data.transpose(1, 0, 2).reshape(grid.nspan, grid.nchord, len(tab.k), -1)
    axes = grid.wing_eta, grid.wing_xi[0]
    for j, a in enumerate(axes):
        nodes[:, j] = np.clip(nodes[:, j], a[0], a[-1])
    initial = RegularGridInterpolator(axes, field)(nodes).transpose(1, 0, 2)
    rows = np.column_stack((np.ones(len(area)), xy)).T
    target = tab.integrated
    if enforce_work:
        rows = np.vstack((rows, modes.h_f[mask].T))
        target = np.concatenate((target, np.concatenate((tab.Q, tab.Qg[..., None]), axis=2)), axis=1)
    # Normalise mixed physical units before testing linear dependencies.
    norm = np.linalg.norm(rows, axis=1)
    scale = np.where(norm > 0, norm, 1.)
    A = (rows / scale[:, None]) * np.sqrt(area)
    B = target / scale[None, :, None]
    delta = np.linalg.pinv(A, rcond=1e-10) @ (B - A @ (initial * np.sqrt(area)[None, :, None]))
    cp = initial + delta / np.sqrt(area)[None, :, None]
    residual = A @ (cp * np.sqrt(area)[None, :, None]) - B
    error = float(np.max(np.abs(residual)) / max(np.max(np.abs(B)), 1.e-14))
    if not np.isfinite(error) or error > 1.e-7:
        raise ValueError(f"TSD pressure transfer cannot preserve the requested loads (error {error:g}). Refine the box grid.")
    change = float(np.linalg.norm(cp-initial) / max(np.linalg.norm(initial), 1e-14))
    return cp, error, change


def add_increment(case, base, index, solver, grid):
    """Add finite-minus-flat TSD on one wing to a coupled DLM or wing/body baseline.

    Other surfaces and body interference remain linear. Generalized forces use the
    same box work as the loads. No local inverse or division by a reference Cp.
    """
    mesh, modes = case.mesh, case.modes
    reg = region(mesh, index)
    mask = reg.mask
    if reg.frame.needs_coupling(mesh.symmetry):
        raise ValueError("tsd_increment on a wing that starts at y = 0 needs a symmetric half model, or "
                         "tsd_interaction true")
    if base.cp is None or base.cpg is None:
        raise ValueError("tsd_increment requires a solved baseline with box pressures")
    reference = TSDSolver(solver.surface, case.mach, None, verbose=False, **grid)
    funcs = panel_modes(mesh, modes, index)
    def solve(local):
        return tsd_gaf_table(solver.surface, case.mach, base.k, case.bref, funcs, modes.names,
                             solver=local, gust=True, x_gust0=gust_origin(mesh), resultants=True)
    t, r = solve(solver), solve(reference)
    for key in ("cp", "cpg", "integrated"):
        setattr(t, key, getattr(t, key) - getattr(r, key))
    gust = gust_component(mesh, mask)                    # the solver takes a unit gust along the normal
    t.cpg = t.cpg * gust
    t.integrated = np.concatenate((t.integrated[..., :-1], t.integrated[..., -1:] * gust), axis=-1)
    # For an increment the projected box field defines modal work, including
    # trim variables whose normalwash is independent of their displacement.
    d, err, change = project(t, mesh, modes, index, enforce_work=False)
    interior = getattr(case.extra.get("zona6_model"), "interior", None)
    if interior is not None and np.any(interior[mask]):
        # Never apply a surface pressure to a box inside a body.
        d[:, interior[mask], :] = 0.
    dq = (modes.h_f[mask].T * mesh.area[mask]) @ d
    base.cp[:, mask] += d[:, :, :-1]
    base.cpg[:, mask] += d[:, :, -1]
    base.Q += dq[:, :, :-1]
    base.Qg += dq[:, :, -1]
    return dict(tsd_increment=solver.surface.name, tsd_transfer_error_before_mask=err,
                tsd_pressure_correction=change, tsd_increment_norm=float(np.linalg.norm(dq)),
                tsd_max_linear_residual=float(max(t.tsd_linear_residuals.max(), r.tsd_linear_residuals.max())))
