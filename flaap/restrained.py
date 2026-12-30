"""Restrained (support-held) basis for the restrained stability derivatives of a free-free FE model.

The *restrained* derivatives (MSC Nastran SOL 144, eq. 2-116 of the Aeroelastic Analysis User's Guide) hold
the structure at the SUPORT degrees of freedom (u_r = 0) and let it deform under the airloads and under the
inertia loads of unit rigid-body accelerations.  In a basis of free-free normal modes held at the support
point (``flaap.trim.reference_attachment``) the support reaction is a point load the modes cannot carry, so
the restrained values are a slowly converging Ritz approximation (HA144A: inertial derivatives 7 - 24 % low).

This module adds the missing shapes, one per rigid-body motion ``k`` (residual-flexibility / inertia-relief
attachment shapes)::

    K psi_k = M R_k      with the support DOFs held (psi_k = 0 there; statically determinate support)

i.e. the static deformation of the held structure under the inertia load of a unit rigid acceleration.  With
them the held basis {phi_e - R C, psi} represents the static response to any load up to the modal truncation
of the *self-equilibrated* part (which the free-free modes carry as well as for the unrestrained derivatives):
an airload F = F_0 + M R a with R^T F_0 = 0 gives K_held^-1 F = (free-free flexibility) F_0 + rigid + psi a.
The psi are K-orthogonalised against the held elastic modes (and dropped when the modes already contain them).

It needs the FE matrices: ``structure nastran`` with a bulk / run deck (``Case.extra['nastran_fe']``, solved
by FLAAP).  A modal-only input (an .f06 / op2 / pch with free-free modes) cannot provide them, and the route
reports the restrained derivatives as unavailable instead of printing the Ritz value.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .maneuver import BODY_MOTIONS, rigid_transform


class RestrainedUnavailable(Exception):
    """The model cannot provide a support-held basis; the message says why."""


def _support_cards(fe) -> list:
    """``[(grid, 'comps')]`` of the SUPORT / SUPORT1 cards of the deck (every SUPORT1 set)."""
    from .io.nastran import _cards
    out = []
    try:
        cards = _cards(fe.deck.path)
    except Exception:                                     # noqa: BLE001 - no deck file to scan
        return out
    for name, d in cards:
        if name == "SUPORT":
            for k in range(0, len(d) - 1, 2):
                if d[k] and d[k + 1]:
                    out.append((int(d[k]), d[k + 1].strip()))
        elif name == "SUPORT1":
            for k in range(1, len(d) - 1, 2):
                if d[k] and d[k + 1]:
                    out.append((int(d[k]), d[k + 1].strip()))
    return out


def _load_space(loads, case, fe, lut, Q, det, ls, Tf, max_cols):
    """Orthonormal basis (nf, r) of the reduced FE loads that ``loads`` can produce.

    ``loads``: (6 Nn, m) sparse or dense loads at the case's modal nodes (SI, aero frame; e.g. the spline
    transpose ``G_f^T`` of :func:`flaap.nodal_loads.force_transfer`).  The column space is compressed by an SVD
    on the loaded node rows, turned into work-conjugate deck loads (``f_d = ls Q^T f`` for forces, ``det Q^T m``
    for moments) and reduced (``Tf^T f``).  Returns ``(basis, rank, truncated)``."""
    G = sp.csr_matrix(loads)
    ids = np.asarray(getattr(case.modal, "node_ids", None) if getattr(case.modal, "node_ids", None) is not None
                     else [], int)
    nmod = np.asarray(case.modal.nodes).shape[0]
    if ids.size != nmod or G.shape[0] != 6 * nmod:
        raise RestrainedUnavailable("the load columns do not match the modal nodes (no grid ids)")
    nz_nodes = np.unique(np.asarray(G.nonzero()[0]) // 6)
    if nz_nodes.size == 0:
        return np.zeros((Tf.shape[1], 0)), 0, False
    rows = (6 * nz_nodes[:, None] + np.arange(6)[None, :]).ravel()
    A = G[rows].toarray()                                         # (6 nt, m) loaded nodes only
    U, s, _ = np.linalg.svd(A, full_matrices=False)               # column space (span is all that matters)
    keep = s > 1e-12 * (s[0] if s.size else 0.0)
    r = int(keep.sum())
    truncated = r > max_cols
    r = min(r, max_cols)
    U = U[:, :r]
    L = U.reshape(nz_nodes.size, 6, r)
    Ld = np.empty_like(L)
    Ld[:, :3] = ls * np.einsum("ji,njk->nik", Q, L[:, :3])        # work-conjugate deck loads
    Ld[:, 3:] = det * np.einsum("ji,njk->nik", Q, L[:, 3:])
    fe_rows = np.array([lut[int(g)] for g in ids[nz_nodes]])
    full_rows = (6 * fe_rows[:, None] + np.arange(6)[None, :]).ravel()
    nn = len(fe.node_ids)
    Lfull = sp.csr_matrix((Ld.reshape(-1, r).ravel(), (np.repeat(full_rows, r), np.tile(np.arange(r), full_rows.size))),
                          shape=(6 * nn, r))
    Lr = np.asarray((Tf.T @ Lfull).todense())
    return Lr, r, truncated


def _inactive_basic_rows(fe, Tf):
    """Exactly zero-stiffness, eliminated basic coordinates, excluding user SPCs and links.

    Project rigid inertia onto the actual retained system. An AUTOSPC may carry
    lumped mass even when the corresponding displacement has no stiffness.
    Limit this exception to independent, unmixed basic coordinates.
    """
    ind = np.asarray(fe.ind_dofs)
    eliminated = ~np.isin(ind, np.asarray(fe.spc_dofs))
    eliminated[np.asarray(fe.free)] = False
    rows = ind[eliminated]
    inactive = np.zeros(Tf.shape[0], bool)
    if rows.size:
        T = fe.T.tocsr()
        # No shared column, coordinate mixing, elastic connection or active DOF.
        cols = np.flatnonzero(eliminated)
        simple = ((np.asarray(T[rows, cols]).ravel() == 1.)
                  & (np.diff(T.indptr)[rows] == 1)
                  & (np.diff(T.tocsc().indptr)[cols] == 1)
                  & (np.diff(Tf.tocsr().indptr)[rows] == 0)
                  & (abs(fe.K[rows]).sum(axis=1).A1 == 0.))
        inactive[rows[simple]] = True
    return inactive


def support_basis(case, kinds, ref, log=print, support=None, loads=None, max_load_shapes=1500) -> dict:
    """Support-held augmentation of the elastic basis of ``case`` (body-axis model of a Nastran deck).

    ``kinds``: the rigid-body DOFs of the model (first ``len(kinds)`` generalized coordinates), ``ref`` their
    reference point (SI, aero frame).  ``support``: ``[(grid, 'comps')]`` to hold (default: the deck's
    SUPORT cards if they match ``kinds``, else the DOFs of the grid nearest to ``ref`` that best restrain the
    rigid motions).  Returns ``{'C', 'M', 'K', 'shapes', 'names', 'info'}``: ``C`` (nr, ne) the attachment of
    the case's elastic modes at the held DOFs, ``M`` / ``K`` the generalized matrices of the case extended by
    the attachment shapes (SI), ``shapes`` (Nn, 6, np) the attachment shapes at the case's modal nodes (SI,
    aero frame, for the splines).  Raises :class:`RestrainedUnavailable`.

    ``loads`` (6 Nn, m) (the spline transpose ``G_f^T`` at the case's modal nodes, SI): *direct* basis instead
    (``info['direct']`` True): the held static responses to the unit rigid inertia loads and to every load the
    spline can apply, K-orthonormal, **replacing** the case's elastic modes.  ``M`` / ``K`` then cover
    ``[rigid, shapes]`` only and ``C`` is (nr, 0).  It holds the exact static solution of the held structure
    under any airload, so restrained and unrestrained derivatives equal the direct FE static solution."""
    fe = case.extra.get("nastran_fe")
    if fe is None:
        raise RestrainedUnavailable(
            f"structure {case.values.get('structure', '?')} gives the route modes only (no stiffness / mass "
            "matrices of a Nastran bulk deck): the support reaction cannot be represented, so a restrained "
            "value would be a free-free-mode (Ritz) approximation - use structure nastran with the bulk / run "
            "deck (.bdf / .dat) to get them")
    if "hinge_MKC" in case.extra:
        raise RestrainedUnavailable("hinge DOFs (hinge_dof) are not supported with the support-held basis")
    modes_full = fe.info.get("modes_full")
    if not modes_full:
        raise RestrainedUnavailable("the FE model keeps no full mode shapes (structure built without "
                                    "flaap.io.nastran_fe.fe_modal_model)")
    v = case.values
    ls, ms = float(v.get("length_scale", 1.0)), float(v.get("mass_scale", 1.0))
    T = case.extra.get("transform")
    Q = np.eye(3) if T is None else T.matrix
    det = 1.0 if T is None else T.det
    tr = np.zeros(3) if T is None else np.asarray(T.translate, float)
    kinds = [str(k) for k in kinds]
    nr = len(kinds)
    names = list(case.names)
    M0, K0 = np.asarray(case.M, float), np.asarray(case.K, float)
    ns = M0.shape[0]
    from .io.nastran_fe import full_mode_key
    elastic = names[nr:ns]
    miss = [n for n in elastic if full_mode_key(modes_full, n) is None]
    if miss:
        raise RestrainedUnavailable(f"elastic coordinates {miss[:4]} are not FE modes of the deck")
    ne = len(elastic)
    nodes_d = np.asarray(fe.nodes, float)                 # deck units, basic
    nn = nodes_d.shape[0]
    # rigid motions (SI unit about ref, aero frame) -> deck DOFs (basic, deck length units)
    nodes_si = (ls * nodes_d) @ Q.T + tr
    A = rigid_transform(nodes_si, ref)                     # (Nn, 6, 6) SI, aero frame
    E = np.zeros((6, nr))
    for j, k in enumerate(kinds):
        E[BODY_MOTIONS[k], j] = 1.0
    Rf = A @ E                                             # (Nn, 6, nr)
    Rd = np.empty_like(Rf)
    Rd[:, :3] = np.einsum("ji,njk->nik", Q, Rf[:, :3]) / ls
    Rd[:, 3:] = det * np.einsum("ji,njk->nik", Q, Rf[:, 3:])
    R = Rd.reshape(-1, nr)
    Kr, Mr, Tf = fe.reduced()
    Tf = sp.csc_matrix(Tf)
    nf = Tf.shape[1]
    inactive = _inactive_basic_rows(fe, Tf)
    removed = int(np.count_nonzero(inactive))
    mass_change = 0.
    if removed:
        original = R.T @ (fe.M @ R)
        R[inactive] = 0.
        retained = R.T @ (fe.M @ R)
        mass_change = float(np.max(abs(np.diag(original-retained)) / np.maximum(abs(np.diag(original)),1.e-30)))
        log(f"  held basis: {removed} isolated AUTOSPC coordinates removed from rigid inertia "
            f"as in the reduced FE model, max diagonal mass change {mass_change:.3g}")
    TT = (Tf.T @ Tf).tocsc()
    Rr = spla.spsolve(TT, Tf.T @ R).reshape(nf, nr)
    res = float(np.linalg.norm(Tf @ Rr - R) / max(np.linalg.norm(R), 1e-300))
    if res > 1e-6:
        raise RestrainedUnavailable(f"the rigid motions {kinds} violate the constraints of the FE model "
                                    f"(relative residual {res:.2e}: SPC / MPC on a rigid-body DOF)")
    # held DOFs: reduced columns, picked through their own grid / component
    ind = np.asarray(fe.ind_dofs)[np.asarray(fe.free)]     # global DOF (CD component) of each reduced column
    col_of = {int(g): j for j, g in enumerate(ind)}
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    how = ""
    if support is None:
        sup = _support_cards(fe) if hasattr(fe, "deck") else []
        if sup:
            cols = [col_of.get(6 * lut[g] + int(c) - 1) for g, cs in sup if g in lut for c in cs]
            if len(cols) == nr and None not in cols and np.linalg.matrix_rank(Rr[cols]) == nr:
                support, how = sup, "SUPORT of the deck"
            else:
                log(f"  restrained basis: the deck's SUPORT {sup} does not restrain exactly the rigid motions "
                    f"{kinds} of the model - the support is chosen at the reference point instead")
    if support is not None:
        H = [col_of.get(6 * lut[g] + int(c) - 1) for g, cs in support if g in lut for c in str(cs)]
        if None in H or len(H) != nr:
            raise RestrainedUnavailable(f"support {support}: not {nr} free DOFs of the FE model")
        how = how or "given support"
        grid = int(support[0][0])
    else:
        has = np.zeros(nn, bool)
        has[ind // 6] = True
        cand = np.where(has)[0]
        ref_d = Q.T @ (np.asarray(ref, float) - tr) / ls
        i0 = int(cand[np.argmin(np.linalg.norm(nodes_d[cand] - ref_d, axis=1))])
        grid = int(fe.node_ids[i0])
        cols = [col_of[6 * i0 + c] for c in range(6) if (6 * i0 + c) in col_of]
        H = []
        for _ in range(nr):                               # greedy: the DOF that adds most to the rank
            best, bs = None, -1.0
            for c in cols:
                if c in H:
                    continue
                s = np.linalg.svd(Rr[H + [c]], compute_uv=False)
                if s.min() > bs:
                    best, bs = c, float(s.min())
            if best is None or bs <= 1e-9 * max(float(np.abs(Rr[cols]).max()), 1e-300):
                raise RestrainedUnavailable(f"the DOFs of grid {grid} (nearest to the reference) cannot hold the "
                                            f"rigid motions {kinds}")
            H.append(best)
        how = f"grid {grid} nearest to the reference"
    comps = "".join(str(int(ind[j]) % 6 + 1) for j in H)
    if np.linalg.matrix_rank(Rr[H]) < nr:
        raise RestrainedUnavailable(f"held DOFs {comps} of grid {grid} do not restrain the rigid motions {kinds}")
    # rigid motions the FE allows but the model does not carry (a full model trimmed with plunge / pitch only):
    # held at the support grid as well, else the held structure is a mechanism (K_ff singular)
    Kr, Mr = sp.csc_matrix(Kr), sp.csc_matrix(Mr)
    kd = float(np.abs(Kr.diagonal()).max()) or 1.0
    other = [k for k in BODY_MOTIONS if k not in kinds]
    H_x, free_other = [], []
    if other:
        E6 = np.zeros((6, len(other)))
        for j, k in enumerate(other):
            E6[BODY_MOTIONS[k], j] = 1.0
        Ro = A @ E6
        Rod = np.empty_like(Ro)
        Rod[:, :3] = np.einsum("ji,njk->nik", Q, Ro[:, :3]) / ls
        Rod[:, 3:] = det * np.einsum("ji,njk->nik", Q, Ro[:, 3:])
        Rod = Rod.reshape(-1, len(other))
        Rod[inactive] = 0.
        Ror = spla.spsolve(TT, Tf.T @ Rod).reshape(nf, len(other))
        for j, k in enumerate(other):
            x = Ror[:, j]
            ok = np.linalg.norm(Tf @ x - Rod[:, j]) <= 1e-6 * max(np.linalg.norm(Rod[:, j]), 1e-300)
            if ok and float(x @ (Kr @ x)) <= 1e-9 * kd * float(x @ x):
                free_other.append(j)
        if free_other:
            gi = lut[grid]
            gcols = [col_of[6 * gi + c] for c in range(6) if (6 * gi + c) in col_of]
            Rall = np.column_stack([Rr, Ror[:, free_other]])
            Hx = list(H)
            for _ in free_other:
                best, bs = None, -1.0
                for c in gcols:
                    if c in Hx:
                        continue
                    s = np.linalg.svd(Rall[Hx + [c]], compute_uv=False)
                    if len(s) == len(Hx) + 1 and s.min() > bs:
                        best, bs = c, float(s.min())
                if best is None or bs <= 1e-9 * max(float(np.abs(Rall[gcols]).max()), 1e-300):
                    raise RestrainedUnavailable(f"the FE model has free rigid motions "
                                                f"{[other[j] for j in free_other]} outside rigid_body_axes and grid "
                                                f"{grid} cannot hold them")
                Hx.append(best)
            H_x = Hx[len(H):]
            log(f"  restrained basis: the FE model also moves freely in {', '.join(other[j] for j in free_other)} "
                f"(not in rigid_body_axes): held at grid {grid} as well (components "
                f"{''.join(str(int(ind[j]) % 6 + 1) for j in H_x)})")
    if H_x:
        comps += " (+ " + "".join(str(int(ind[j]) % 6 + 1) for j in H_x) + " for the motions outside the model)"
    # attachment shapes: K_ff psi_f = (M R)_f, psi_H = 0
    f = np.setdiff1d(np.arange(nf), list(H) + list(H_x))
    rhs = (Mr @ Rr)[f]
    try:
        lu = spla.splu(Kr[f][:, f].tocsc())
    except RuntimeError:
        from .io.nastran_fe import _SINGULAR, _SINGULAR_ADVICE, NastranCardError
        raise NastranCardError(f"{_SINGULAR} with the support held", advice=_SINGULAR_ADVICE) from None
    psi_r = np.zeros((nf, nr))
    psi_r[f] = lu.solve(np.asarray(rhs))
    Psi = Tf @ psi_r                                       # full basic, deck units
    Kf, Mf = fe.K, fe.M
    Phi = np.column_stack([modes_full[full_mode_key(modes_full, n)].reshape(-1) for n in elastic]) if ne else np.zeros((6 * nn, 0))
    om = np.array([fe.info["omega_full"][n] for n in elastic])
    # attachment C of the elastic modes at the held DOFs (reduced coordinates through their own grid's rows)

    def held_values(X):
        out = np.zeros((len(H), X.shape[1]))
        for r, j in enumerate(H):
            g = int(ind[j]) // 6
            col = Tf[:, j].toarray().ravel()
            rows = slice(6 * g, 6 * g + 6)
            out[r] = col[rows] @ X[rows]
        return out
    s = ms * ls * ls
    if loads is not None:
        # direct static basis: the held structure under the inertia loads of unit rigid accelerations (the
        # attachment shapes) and under every load the spline can apply (K_ff y = L_f, y_H = 0).  It contains the
        # exact held static response to any airload, so the restrained derivatives are those of the direct
        # static solution with the support DOFs held (no modal truncation, massless DOFs included), and the
        # unrestrained (mean-axes) ones too: their inertia-relief part is K_held^-1 M R.  The free-free modes
        # of the case are not used (their truncation, or an inaccurate eigensolution, cannot enter).
        Lr, rank, trunc = _load_space(loads, case, fe, lut, Q, det, ls, Tf, max_load_shapes)
        Y = np.zeros((nf, Lr.shape[1]))
        if Lr.shape[1]:
            Y[f] = lu.solve(np.asarray(Lr[f]))
        Xf = Tf @ np.column_stack([psi_r, Y])
        k0 = np.einsum("ik,ik->k", Xf, Kf @ Xf)
        Xf = Xf[:, k0 > 0] / np.sqrt(k0[k0 > 0])[None, :]          # unit K-norm: scale-free rank test
        Gm = Xf.T @ (Kf @ Xf)
        w, V = np.linalg.eigh(0.5 * (Gm + Gm.T))
        ok = w > 1e-10 * max(float(w.max(initial=0.0)), 1e-300)
        Psi = (Xf @ V[:, ok]) / np.sqrt(w[ok])[None, :]             # K-orthonormal, deck units
        npsi = Psi.shape[1]
        names = [f"static_{i + 1}" for i in range(npsi)]
        C = np.zeros((nr, 0))
        info = {"support": f"{how}: grid {grid} components {comps}", "rigid_residual": res, "dropped": [],
                "direct": True, "load_rank": rank, "load_shapes": npsi, "load_truncated": bool(trunc)}
        if trunc:
            log(f"  restrained basis: the spline load space has rank > {max_load_shapes}; only the "
                f"{max_load_shapes} largest load directions are used (restrained values approximate)")
        hv = held_values(Psi) if npsi else np.zeros((nr, 0))
        info["held_residual"] = float(np.abs(hv).max()) if npsi else 0.0
        MP, KP = Mf @ Psi, Kf @ Psi
        n2 = nr + npsi
        Ma, Ka = np.zeros((n2, n2)), np.zeros((n2, n2))
        Ma[:nr, :nr] = s * (R.T @ (Mf @ R))
        Ma[nr:, nr:] = s * (Psi.T @ MP)
        Ka[nr:, nr:] = s * (Psi.T @ KP)
        Ma[nr:, :nr] = s * (MP.T @ R)
        Ma[:nr, nr:] = Ma[nr:, :nr].T
    else:
        C = np.linalg.solve(held_values(R), held_values(Phi)) if ne else np.zeros((nr, 0))
        # K-orthogonalise against the held elastic modes (K R = 0): psi' = psi - (Phi - R C) diag(1/om^2) Phi^T K psi
        if ne:
            B = Phi.T @ (Kf @ Psi)
            Psi = Psi - (Phi - R @ C) @ (B / (om ** 2)[:, None])
        kpp = np.einsum("ik,ik->k", Psi, Kf @ Psi)
        k_orig = np.einsum("ik,ik->k", Tf @ psi_r, Kf @ (Tf @ psi_r))
        keep = [k for k in range(nr) if kpp[k] > 1e-9 * max(k_orig[k], 1e-300)]
        info = {"support": f"{how}: grid {grid} components {comps}", "rigid_residual": res,
                "dropped": [kinds[k] for k in range(nr) if k not in keep],
                "share": {kinds[k]: float(kpp[k] / max(k_orig[k], 1e-300)) for k in range(nr)}, "direct": False}
        Psi = Psi[:, keep]
        names = [f"support_{kinds[k]}" for k in keep]
        npsi = len(keep)
        if npsi:
            gm = np.einsum("ik,ik->k", Psi, Mf @ Psi)
            Psi = Psi / np.sqrt(gm)[None, :]
        hv = held_values(Psi) if npsi else np.zeros((nr, 0))
        info["held_residual"] = float(np.abs(hv).max()) if npsi else 0.0
        MP, KP = Mf @ Psi, Kf @ Psi
        n2 = ns + npsi
        Ma, Ka = np.zeros((n2, n2)), np.zeros((n2, n2))
        Ma[:ns, :ns], Ka[:ns, :ns] = M0, K0
        Ma[ns:, ns:] = s * (Psi.T @ MP)
        Ka[ns:, ns:] = s * (Psi.T @ KP)
        Ma[ns:, :nr] = s * (MP.T @ R)
        Ma[ns:, nr:ns] = s * (MP.T @ Phi)
        Ka[ns:, nr:ns] = s * (KP.T @ Phi)
        Ma[:ns, ns:], Ka[:ns, ns:] = Ma[ns:, :ns].T, Ka[ns:, :ns].T
    # check: the rigid / elastic blocks of the case equal the FE products (units, orientation)
    Mrr = s * (R.T @ (Mf @ R))
    info.update(inactive_coordinates=removed, inactive_mass_change=mass_change)
    info["rigid_mass_check"] = float(np.abs(Mrr - M0[:nr, :nr]).max() / max(np.abs(M0[:nr, :nr]).max(), 1e-300))
    # shapes at the modal nodes (SI, aero frame)
    ids = np.asarray(getattr(case.modal, "node_ids", None) if getattr(case.modal, "node_ids", None) is not None
                     else [], int)
    if ids.size != np.asarray(case.modal.nodes).shape[0]:
        raise RestrainedUnavailable("the modal nodes carry no grid ids")
    rows = np.array([lut[int(g)] for g in ids])
    P = Psi.reshape(nn, 6, npsi)[rows]
    shp = np.empty_like(P)
    shp[:, :3] = np.einsum("ij,njk->nik", Q, P[:, :3]) * ls
    shp[:, 3:] = det * np.einsum("ij,njk->nik", Q, P[:, 3:])
    return {"C": C, "M": Ma, "K": Ka, "shapes": shp, "names": names, "info": info}
