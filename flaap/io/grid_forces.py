"""Grid force balance for assembled linear Nastran FE models.

Forces act ON the grid, in the basic Cartesian frame and original deck
units. Each column is a static case, time instant, or complex phasor.
The MPC term is the combined effect of elimination, including rigid links.
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path
import numpy as np


def _columns(fe, x, name, shape=None):
    if x is None:
        if shape is None:
            raise ValueError(f"Missing {name}")
        return np.zeros(shape)
    a = np.asarray(x)
    if a.ndim == 1:
        a = a[:, None]
    elif a.ndim == 2 and a.shape == (len(fe.nodes), 6):
        a = a.reshape(-1, 1)
    if (a.ndim != 2 or a.shape[0] != fe.ndof or not a.shape[1] or
            (shape is not None and a.shape != shape) or not np.isfinite(a).all()):
        raise ValueError(f"Expected finite {name} of shape (6*nnode, nsamples)")
    return a


def _lift_independent_forces(fe, reduced):
    basic = np.zeros((fe.ndof, reduced.shape[1]), dtype=reduced.dtype)
    basic[fe.ind_dofs] = reduced
    if fe.deck.cd:
        for i, g in enumerate(fe.node_ids):
            cd = fe.deck.cd.get(g, 0)
            if cd:
                axes = fe.deck.frames[cd].axes_at(fe.nodes[i])
                sl = slice(6*i, 6*i+6)
                basic[sl] = np.kron(np.eye(2), axes.T) @ basic[sl]
    return basic


def balance(fe, u, *, acceleration=None, applied=None, damping=None):
    """Recover net forces and reactions without suppressing free residuals.

    damping is a supplied resisting vector C v (or its complex equivalent).
    For modes, use mass-normalized U and acceleration = -U * omega**2.
    Constraint reactions are exact for equilibrium states. For approximate
    states, residual reports the unbalanced load on free independent DOFs.
    """
    u = _columns(fe, u, "displacement")
    a = _columns(fe, acceleration, "acceleration", u.shape)
    f = _columns(fe, applied, "applied load", u.shape)
    d = _columns(fe, damping, "damping", u.shape)
    if fe.info.get("spc_enforced"):
        raise ValueError("Nonzero prescribed motion requires the enforced solution")
    elastic, inertia = -(fe.K @ u), -(fe.M @ a)
    needed = -(elastic + inertia + f - d)
    red = fe.T.T @ needed
    # Restrict to the independent coordinates first. Anything left in
    # needed after lifting is orthogonal to admissible MPC motion.
    mpc = needed - _lift_independent_forces(fe, red)
    fixed = np.isin(fe.ind_dofs, fe.spc_dofs)
    auto = np.zeros(len(red), bool)
    auto[fe.info.get("removed", [])] = True
    spc = _lift_independent_forces(fe, red * fixed[:, None])
    autospc = _lift_independent_forces(fe, red * auto[:, None])
    residual = spc + autospc + mpc - needed
    return dict(applied=f, elastic=elastic, inertia=inertia, damping=-d,
                spc=spc, autospc=autospc, mpc=mpc, residual=residual)


def element_forces(fe, u, acceleration=None, ids=None):
    """Yield eid, basic DOF indices, elastic and inertial contributions."""
    if not fe.element_matrices:
        raise ValueError("Rebuild the FE with recover_all=True")
    u = _columns(fe, u, "displacement")
    a = _columns(fe, acceleration, "acceleration", u.shape)
    for eid in sorted(fe.element_matrices if ids is None else set(ids)):
        dofs, K, M = fe.element_matrices[eid]
        elastic = -K @ u[dofs] if K is not None else np.zeros_like(u[dofs])
        inertia = -M @ a[dofs] if M is not None else np.zeros_like(a[dofs])
        yield eid, dofs, elastic, inertia


def resultant(fe, forces, *, grids=None, origin=(0., 0., 0.)):
    """Sum forces and transport moments to a specified point in deck units."""
    F = _columns(fe, forces, "forces").reshape(len(fe.nodes), 6, -1)
    p = np.asarray(origin, float)
    if p.shape != (3,) or not np.isfinite(p).all():
        raise ValueError("Expected finite three-component origin")
    mask = np.ones(len(fe.nodes), bool)
    if grids is not None:
        selected = set(grids)
        mask = np.isin(fe.node_ids, list(selected))
        if not selected or mask.sum() != len(selected):
            raise ValueError("Empty selection or unknown grid")
    A = F[mask]
    total = A.sum(axis=0)
    total[3:] += np.cross((fe.nodes[mask]-p)[:, None, :], A[:, :3].transpose(0, 2, 1)).sum(0).T
    return total


def write_csv(path, fe, u, **loads):
    """Emit element contributions and constraint rows, including imbalance."""
    terms = balance(fe, u, **loads)
    cols = terms["elastic"].shape[1]
    sums = {key: np.zeros_like(terms[key]) for key in ("elastic", "inertia")}
    if any(np.iscomplexobj(t) for t in terms.values()):
        raise ValueError("Use balance() for complex phasors, CSV expects real cases")
    scale = {key:np.zeros_like(a,dtype=float) for key,a in sums.items()}
    with Path(path).open("w", newline="", encoding="utf8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["sample", "grid", "source", "element", "Fx", "Fy", "Fz", "Mx", "My", "Mz"])

        def emit(index, tag, eid, block):
            for j in range(cols):
                if tag == "residual" or np.any(block[:, j]):
                    writer.writerow([j+1, fe.node_ids[index], tag, eid, *block[:, j]])

        for eid, dofs, elastic, inertia in element_forces(fe, u, loads.get("acceleration")):
            nodes, inv = np.unique(dofs//6, return_inverse=True)
            for key, vec in (("elastic", elastic), ("inertia", inertia)):
                np.add.at(sums[key], dofs, vec)
                np.add.at(scale[key], dofs, abs(vec))
                local = np.zeros((len(nodes), 6, cols), dtype=vec.dtype)
                np.add.at(local, (inv, dofs % 6), vec)
                for node, block in zip(nodes, local):
                    emit(node, key, eid, block)
        for key, value in terms.items():
            if key in sums:
                error = np.linalg.norm(value - sums[key], axis=0)
                ref = np.linalg.norm(value, axis=0)
                tol = 1.e-7*ref+1.e-12*np.linalg.norm(scale[key],axis=0)
                if np.any(error > tol):
                    raise RuntimeError(f"{key} element terms do not match assembled forces")
            else:
                for i, block in enumerate(value.reshape(-1, 6, cols)):
                    emit(i, key, "", block)
    return terms


def main():
    from .nastran_fe import build_nastran_fe
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("deck", type=Path)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--modes", type=int)
    group.add_argument("--sid", type=int)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if args.out.resolve() == args.deck.resolve() or args.out.suffix.lower() != ".csv":
        ap.error("Select a separate CSV output file")
    fe = build_nastran_fe(str(args.deck), recover_all=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.modes is not None:
        if args.modes <= 0:
            ap.error("Expected a positive number of modes")
        modes = fe.modes(args.modes)
        u = modes.shapes.reshape(fe.ndof, -1)
        data = write_csv(args.out, fe, u, acceleration=-u*modes.omega**2)
    else:
        f = fe.load_vector(args.sid)
        data = write_csv(args.out, fe, fe.static(f), applied=f)
    for name in ("spc", "autospc", "residual"):
        print(name, "max absolute component", np.max(np.abs(data[name])))


if __name__ == "__main__":
    main()
