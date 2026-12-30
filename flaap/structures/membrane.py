"""Static directional relaxation of the mean compressive strain in thin skins.

This is a small-displacement, unilateral energy model. It does not compute
wrinkle wavelengths or account for assembly prestress. Element modes that
are orthogonal in elastic energy to uniform directional extension retain
their stiffness. The dynamic model and its mass matrix are left unchanged.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def extension_operator(fe, element_ids, direction):
    """The component of element strain along a tangent, in energy coordinates."""
    direction = np.asarray(direction, float)
    if direction.shape != (3,) or not np.isfinite(direction).all() or np.linalg.norm(direction) == 0:
        raise ValueError("Provide a nonzero 3D direction")
    direction = direction / np.linalg.norm(direction)
    ids = list(element_ids)
    shells = {e[0] for group in fe.deck.shells.values() for e in group}
    if not ids or len(set(ids)) != len(ids) or not set(ids) <= shells:
        raise ValueError("Provide unique triangular or quadrilateral skin element IDs")
    ind, cols, vals = [], [], []
    for i, eid in enumerate(ids):
        if eid not in fe.recovery:
            raise ValueError(f"Build the FE with recovery_ids including shell {eid}")
        dofs, ke = fe.recovery[eid]
        xyz = fe.nodes[dofs[::6]//6]
        xyz = xyz - xyz.mean(axis=0)
        _, singular, axes = np.linalg.svd(xyz, full_matrices=False)
        if singular[1] <= 1.e-10*singular[0]:
            raise ValueError(f"Degenerate shell {eid}")
        normal = axes[-1]
        tangent = direction - normal*(direction @ normal)
        if np.linalg.norm(tangent) < 1.e-8:
            raise ValueError(f"The relaxation direction is normal to shell {eid}")
        tangent /= np.linalg.norm(tangent)
        mode = np.zeros((len(xyz),6))
        mode[:,:3] = np.outer(xyz @ tangent, tangent)
        ka = ke @ mode.ravel()
        energy = mode.ravel() @ ka
        if not np.isfinite(energy) or energy <= 0:
            raise ValueError(f"Nonpositive extensional stiffness for shell {eid}")
        ind.extend([i]*len(dofs))
        cols.extend(dofs)
        vals.extend(ka/np.sqrt(energy))
    return sparse.csr_matrix((vals,(ind,cols)),shape=(len(ids),fe.ndof))


def equilibrate(K, f, B, *, retention=0., tol=1.e-7, max_iter=30, callback=None):
    """For symmetric K minimise (u'Ku - (1-retention)||min(Bu,0)||²)/2 - f'u.

    B has energy-normalized rows, representing distinct elements. A line
    search handles changes to the set of elements in compression. Return
    only a finite state satisfying the updated (unfrozen) residual.
    """
    K, B = sparse.csc_matrix(K), sparse.csr_matrix(B)
    f = np.asarray(f,float)
    if not (0 <= retention <= 1 and 0 < tol < 1 and max_iter > 0):
        raise ValueError("Invalid compression retention, tolerance or maximum iteration count")
    if (K.shape != (f.size,f.size) or f.ndim != 1 or B.shape[1]!=len(f)
            or not np.isfinite(f).all() or not np.isfinite(K.data).all() or not np.isfinite(B.data).all()):
        raise ValueError("Invalid stiffness, operator or force vector")
    c = 1.-retention
    u = np.zeros_like(f)
    history = []
    scale = np.linalg.norm(f) or 1.
    for i in range(max_iter+1):
        proj = B @ u
        r = K @ u - f - c*(B.T @ np.minimum(proj,0.))
        err = float(np.linalg.norm(r)/scale)
        history.append(err)
        if callback is not None:
            callback(i, err, int((proj<0).sum()))
        if err <= tol:
            return u, dict(iterations=i,residual=err,history=history,compressed=int((proj<0).sum()),
                           elements=int(len(proj)),retention=retention)
        if i == max_iter:
            break
        active = B[proj<0]
        tangent = (K - c*(active.T @ active)).tocsc()
        # Balance the shell director and translational stiffnesses before
        # pivoting. Near-zero pivots still trigger row exchanges.
        diag = np.abs(tangent.diagonal())
        S = sparse.diags(1./np.sqrt(np.where(diag > 0., diag, 1.)))
        lu = splu((S @ tangent @ S).tocsc(), diag_pivot_thresh=0.1)
        step = S @ lu.solve(S @ (-r))
        del lu
        slope = r @ step
        if not np.isfinite(step).all() or not slope < 0:
            raise RuntimeError("Singular or unstable skin model")
        # Compare changes in energy instead of subtracting two large
        # nearly equal total energies on stiff thin-shell meshes.
        bstep = B @ step
        quad = step @ (K @ step)
        z = np.minimum(proj, 0.)
        length = 1.
        while True:
            inc = length*bstep
            dz = np.minimum(proj + inc,0.)-z
            diff = length*slope + .5*(length**2*quad - c*(dz@dz + 2*z@(dz-inc)))
            if diff <= 1.e-4*length*slope:
                break
            length *= .5
            if length < 1.e-9:
                raise RuntimeError(f"Relaxed skin line search stalled at residual {err:g}")
        u += length*step
    raise RuntimeError(f"Relaxed skin residual {history[-1]:g} after {max_iter} iterations")


def static_skin(fe, F, operator, *, load_jacobian=None, **options):
    """Solve using original constraints, with optional loads F + J u in deck units.

    The linear aerodynamic feedback J need not be symmetric. In that case
    the step test uses directional incremental work along the search line,
    and convergence still requires the full updated force residual. This
    equilibrium test cannot certify dynamic stability.
    """
    if fe.info.get("spc_enforced"):
        raise ValueError("Prescribed nonzero motion is not supported")
    F = np.asarray(F,float).reshape(fe.ndof)
    if not np.isfinite(F).all():
        raise ValueError("All applied forces and moments must be finite")
    K, _, T = fe.reduced()
    if load_jacobian is not None:
        if load_jacobian.shape != (fe.ndof, fe.ndof):
            raise ValueError("Expected a square load derivative in full FE coordinates")
        K = K - T.T @ sparse.csc_matrix(load_jacobian) @ T
    # Measure moments as equivalent forces at a characteristic lever arm.
    # This congruence keeps the convergence test independent of length units.
    length = float(np.ptp(fe.nodes, axis=0).max())
    if not np.isfinite(length) or length <= 0:
        raise ValueError("A finite positive reference length is required")
    rotations = fe.ind_dofs[fe.free] % 6 >= 3
    D = sparse.diags(np.where(rotations, 1./length, 1.))
    T = T @ D
    u, info = equilibrate((D @ K @ D).tocsc(), T.T @ F, (operator @ T).tocsr(), **options)
    info["moment_arm"] = length
    result = (T @ u).reshape(-1, 6)
    removed = fe.info.get("removed")
    if removed is not None and len(removed):
        total = F if load_jacobian is None else F + load_jacobian @ result.ravel()
        unsupported = fe.T[:, removed].T @ total
        if np.max(np.abs(unsupported)) > 1.e-9 * np.max(np.abs(total)):
            raise ValueError("Load applied to a degree of freedom without stiffness")
    return result, info


def main(argv=None):
    """Run a static load set. The axis is in the deck basic coordinates."""
    import argparse
    import json
    from pathlib import Path
    from ..io.nastran_fe import read_fe_deck, build_nastran_fe

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deck", required=True, type=Path)
    parser.add_argument("--pid", type=int, nargs="+", required=True, help="Skin property IDs")
    parser.add_argument("--direction", type=float, nargs=3, required=True)
    parser.add_argument("--sid", type=int, required=True, help="Load set ID")
    parser.add_argument("--retention", type=float, default=0., help="Fraction of compression stiffness")
    parser.add_argument("--out", type=Path, required=True, help="Output CSV in deck units")
    args = parser.parse_args(argv)
    deck = read_fe_deck(str(args.deck))
    selected = [(e[0], e[1]) for cards in deck.shells.values() for e in cards if e[1] in args.pid]
    missing = set(args.pid) - {pid for _, pid in selected}
    if missing:
        parser.error(f"No shells for property IDs {sorted(missing)}")
    ids = [eid for eid, _ in selected]
    fe = build_nastran_fe(deck, recovery_ids=ids)
    B = extension_operator(fe, ids, args.direction)
    F = fe.load_vector(args.sid)
    u, info = static_skin(fe, F, B, retention=args.retention)
    if args.out.resolve() == args.deck.resolve():
        parser.error("Output path must differ from the input deck")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.out, np.column_stack([fe.node_ids, u]), delimiter=",",
               header="GRID,ux,uy,uz,rx,ry,rz", comments="", fmt=["%d"] + ["%.12g"]*6)
    print(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    main()
