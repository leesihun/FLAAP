"""Two-way frequency-domain coupling of local TSD corrections to DLM and body sources.

For the baseline A x = w, x contains wing pressure jumps and optional body source
strengths. On patch i define external influence E_i = A[i,~i].  The local pressure
increment is d_i = d_motion_i - J_i E_i x[~i], where J_i is the difference of
linearized finite-thickness and flat TSD responses to an induced normalwash.
Solve A x = w + sum_i S_i d_i with S_i = A[i,i] embedded in the patch rows.
Rows and columns for buried boxes are removed from the correction, preserving
the original continuation equation there. Each TSD mean is local and fixed.

A wing that starts at a body side: its TSD flow is mirrored about the root (flat wall), so
the local solution already holds the reflection that the body (and the carry-through boxes)
give in the panel model. With W_i the influence of patch i mirrored about its own root, the
wash that the local flow does not know is E_i x[~i] + (A[i,i] - W_i) x_i and the pressure
increment enters through S_i = W_i. W_i = A[i,i] for a horizontal wing that starts on y = 0
of a symmetric model. The same split serves every other attitude: wings with dihedral, fins,
antisymmetric and full-span models, a ground plane (:mod:`.tsd_region`).
"""
from __future__ import annotations

from types import SimpleNamespace
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from ..geometry import AeroMesh, _spacing
from .dlm import DLM
from .tsd_region import region
from .tsd_transfer import coordinates, panel_modes, project


def regions(value):
    """Comma separated surface names, each optionally followed by :profile.  Adjoining panels of one cranked wing are
    one region: ``inner+outer``."""
    result = []
    seen = set()
    if isinstance(value,(list,tuple)):
        value = ",".join(map(str,value))
    for raw in str(value).split(","):
        name, sep, profile = (s.strip() for s in raw.partition(":"))
        if not name or name in seen or (sep and (not profile or ":" in profile)):
            raise ValueError("Use distinct surface names in tsd_increment, e.g. wing,tail:naca0006")
        seen.add(name)
        result.append((name,profile or None))
    return result


def _factor(external, rank):
    """Complex spatial basis and coordinates, keeping all resolved directions by default."""
    if not external.size:
        return external[:, :0], external[:0], 0.
    u,s,v = np.linalg.svd(external, full_matrices=False)
    n = int(np.count_nonzero(s > s[0]*np.finfo(float).eps*max(external.shape)))
    if rank is not None:
        if int(rank) != rank or rank < 1:
            raise ValueError("Induced-field rank must be a positive integer")
        n = min(n, int(rank))
    loss = float(np.linalg.norm(s[n:])/max(np.linalg.norm(s),1.e-30))
    return u[:, :n], s[:n,None]*v[:n], loss


def _to_wing(solver, samples, mesh, index):
    """Values at the boxes of a region (box order of the mesh) interpolated to the TSD wing nodes."""
    if not samples.shape[1]:
        return None
    reg = region(mesh, index)
    owner = mesh.surface_id[reg.mask]
    out = np.empty((solver.nspan, solver.nchord, samples.shape[1]), samples.dtype)
    at = np.searchsorted(reg.kinks, solver.wing_y + 1e-9 * max(1.0, solver.wing_y[-1]))
    for p, (i, panel) in enumerate(zip(reg.ids, reg.panels)):
        rows = at == p
        if rows.any():
            out[rows] = _panel_to_nodes(panel, samples[owner == i], solver.wing_x[rows], solver.wing_y[rows])
    return out.reshape(-1, samples.shape[1])


def _panel_to_nodes(s, samples, x, y):
    se = _spacing(s.nspan,s.span_spacing)
    ce = _spacing(s.nchord,s.chord_spacing)
    axes = ((se[1:]+se[:-1])*.5, .25*ce[:-1]+.75*ce[1:])
    position = coordinates(s, x, y[:, None])
    for i,ax in enumerate(axes):
        position[...,i] = np.clip(position[...,i],ax[0],ax[-1])
    interp = RegularGridInterpolator(axes,samples.reshape(s.nspan,s.nchord,-1))
    return interp(position)


def _local(case,index,solver,reference,funcs,k,x0,basis,gust_scale):
    """Compute ordinary and induced columns in the same two sparse solves."""
    induced = _to_wing(solver,basis,case.mesh,index)
    def response(local):
        _,_,cp,loads = local.generalized_forces(
            k,case.bref,funcs,gust=True,x_gust0=x0,resultants=True,induced=induced)
        return cp.reshape(-1,cp.shape[-1]), loads
    a,f = response(solver)
    b,g = response(reference)
    delta, forces = a-b, f-g
    gust = len(funcs)
    delta[:,gust] *= gust_scale
    forces[:,gust] *= gust_scale
    # Keep the final column separate as required by project. All columns
    # use the same force and first-moment constraints.
    tmp = SimpleNamespace(k=[k],tsd_solver=solver,cp=delta[None,:,:-1],
                          cpg=delta[None,:,-1],integrated=forces[None])
    d,err,change = project(tmp,case.mesh,case.modes,index,enforce_work=False)
    return d[0,:,:gust+1], d[0,:,gust+1:], err, change


def wall_operator(mesh, reg, mach):
    """k, bref -> influence of the boxes of the region alone, mirrored about the plane of their root."""
    mask = reg.mask
    corners = np.array(reg.frame.local(mesh.corners[mask]))
    corners[..., 1] -= reg.frame.y0
    alone = AeroMesh(corners, mesh.surface_id[mask], mesh.strip_id[mask], mesh.chord_index[mask],
                     mesh.surfaces, symmetry="symmetric")
    return DLM(alone, mach).aic


def solve_blocks(A, rhs, patches):
    """Solve for all pressure/source unknowns. Verify the original equations per RHS.

    A patch is ``(ids, other, motion, jac, external, hidden[, source])``: ``external`` acts on the unknowns ``other``
    (they may include ``ids``), ``source`` replaces A[ids, ids] as the operator of the increment."""
    lhs = np.array(A,complex,copy=True)
    b = np.array(rhs,complex,copy=True)
    processed = []
    used = set()
    for ids, other, motion, jac, external, hidden, *own in patches:
        if used.intersection(ids):
            raise ValueError("Overlapping TSD regions")
        used.update(ids)
        source = np.array(own[0] if own else A[np.ix_(ids,ids)],copy=True)
        source[:,hidden] = 0.
        source[hidden] = 0.
        lhs[np.ix_(ids,other)] += (source @ jac) @ external
        b[ids] += source @ motion
        processed.append((ids, other, motion, jac, external, source))
    sol = np.linalg.solve(lhs,b)
    residual = A @ sol - rhs
    for ids, other, motion, jac, external, source in processed:
        residual[ids] -= source @ (motion - jac @ (external @ sol[other]))
    scale = np.maximum(np.maximum(np.linalg.norm(rhs,axis=0),np.linalg.norm(b,axis=0)),1.e-14)
    err = float(np.max(np.linalg.norm(residual,axis=0)/scale))
    if not np.isfinite(sol).all() or not np.isfinite(err) or err > 1.e-7:
        raise ValueError(f"TSD interaction failed the coupled residual check ({err:.3g})")
    return sol,err


def interact(case,tab,model,regions_to_solve,rank=None):
    """Replace pressures, body pressures and generalized loads using the same solution."""
    mesh, modes = case.mesh,case.modes
    if tab.cp is None or tab.cpg is None:
        raise ValueError("TSD interaction needs box pressures.")
    body = getattr(tab,"zona6_bodies",None)
    inside = np.zeros(mesh.n,bool) if body is None else np.asarray(model.interior,bool)
    if body is not None and getattr(mesh,"gust_dir",None) is not None:
        if not np.allclose(mesh.gust_dir,[0.,0.,1.]):
            raise ValueError("The coupled wing/body gust is vertical.")
    funcs = {}
    masks = {}
    walls = {}
    local = np.zeros(mesh.n,bool)
    for idx, solver, reference in regions_to_solve:
        reg = region(mesh,idx)
        mask = masks[idx] = reg.mask
        if np.any(mask & local):
            raise ValueError("TSD regions must be distinct surfaces.")
        if np.all(inside[mask]):
            raise ValueError("TSD region has no exposed boxes.")
        solver.require_converged_mean_flow()
        reference.require_converged_mean_flow()
        funcs[idx] = panel_modes(mesh,modes,idx)
        if not reg.frame.mirrored_in_model(mesh):
            walls[idx] = wall_operator(mesh,reg,case.mach)
        local |= mask
    if not funcs:
        raise ValueError("No TSD regions")
    diagnostics = []
    changes = np.zeros(5)
    for j,k in enumerate(tab.k):
        A = model.aic(k) if body is None else model._mats(k)[0]
        rhs = np.column_stack((model.normalwash(k),model.gust_normalwash(k)))
        rhs[:mesh.n][inside] = 0.
        surface_blocks = []
        checks = []
        for idx,solver,reference in regions_to_solve:
            ids = np.flatnonzero(masks[idx])
            other = np.setdiff1d(np.arange(len(A)),ids)
            own = A[np.ix_(ids,ids)]
            influence = A[np.ix_(ids,other)]
            if idx in walls:                                 # what the wall at the root does not account for
                alone = walls[idx](k,case.bref)
                extra = np.where(inside[ids][:,None],0.,own-alone)
                other = np.concatenate((other,ids))
                influence = np.hstack((influence,extra))
                own = alone
            u,b,loss = _factor(influence,rank)
            phase = np.exp(-1j*(k/case.bref)*(mesh.colloc[ids,0]-model.x_gust0))
            scale = -model.gust_normalwash(k)[ids]/phase
            if not np.allclose(scale,scale[0]):
                raise ValueError("Inconsistent gust direction on TSD region")
            d,J,err,change = _local(case,idx,solver,reference,funcs[idx],k,model.x_gust0,u,scale[0])
            surface_blocks.append((ids,other,d,J,b,inside[ids],own))
            checks.append(dict(name=solver.surface.name, rank=int(len(b)), truncation=loss,
                transfer_error=err,projection_change=change,linear_residual=float(
                    max(solver.last_linear_residual,reference.last_linear_residual))))
        x, residual = solve_blocks(A,rhs,surface_blocks)
        cp = x[:mesh.n]
        before = np.column_stack((tab.cp[j],tab.cpg[j]))
        changes[0] += np.linalg.norm((cp-before)[local & ~inside])**2
        changes[1] += np.linalg.norm((cp-before)[~local & ~inside])**2
        q = (modes.h_f.T*(mesh.area*~inside)) @ cp
        if body is not None:
            _,Pb,Pbw = model._mats(k)
            bp = model.bodies
            cb = Pb @ x[mesh.n:] + Pbw @ cp
            old = np.column_stack((model.body_cp[j],model.body_cpg[j]))
            changes[2] += np.linalg.norm(cb-old)**2
            model.body_cp[j],model.body_cpg[j] = cb[:,:-1],cb[:,-1]
            body["cp"][j],body["cpg"][j] = cb[:,:-1],cb[:,-1]
            hb = np.einsum("bk,bkm->bm",bp.normal,model.bm.d)
            q -= (hb.T*bp.area) @ cb
        changes[3] += np.linalg.norm(q[:,:-1]-tab.Q[j])**2
        changes[4] += np.linalg.norm(q[:,-1]-tab.Qg[j])**2
        tab.cp[j],tab.cpg[j] = cp[:,:-1],cp[:,-1]
        tab.Q[j],tab.Qg[j] = q[:,:-1],q[:,-1]
        diagnostics.append(dict(k=float(k),residual=residual,surfaces=checks))
    if not np.isfinite(changes).all():
        raise ValueError("Nonfinite pressure or generalized load in TSD coupling")
    results = dict(zip(("region_cp","other_cp","body_cp","Q","Qg"),np.sqrt(changes).tolist()))
    return results, diagnostics
