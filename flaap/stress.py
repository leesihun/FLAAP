"""Element stresses of a static load case (trim) from the full finite element solution.

The trimmed nodal loads (aerodynamic + inertia + applied, :mod:`flaap.loads_net`) are applied to the FE model of the
structure and the static solution ``K u = F`` gives the displacements of every node, so the stresses carry no modal
truncation.  A free-flying model is solved by inertia relief: the part of ``F`` that the trim leaves unbalanced
(directions that are not trimmed, such as the drag) is balanced by the rigid-body inertia and the rigid motion is
removed; it does not strain the structure.

Recovery at the element centroid

shells (CQUAD4 / CTRIA3, plate, shell meshes)
    ``eps(z) = eps0 + z kappa`` (``z`` along the element normal, from the element plane) of the element's own strain
    field; resultants ``N = A eps0 + B kappa``, ``M = B eps0 + D kappa``; face stresses.  PSHELL:
    ``N / T +/- 6 M / (r T^2)`` with ``r = 12 I / T^3``.  Laminates: the stresses of every ply in its own axes.
bars / beams
    axial force, bending moments and torque at both ends; ``N / A`` and the bending stress at the recovery points
    (PBAR C1 ... F2) or the section corners (PBARL / PBEAML).
rods, shear panels, solids
    ``N / A``; panel shear stress; stress tensor at the centroid.

Element axes of the shell results (as MSC Nastran prints them): z the element normal; x for a CTRIA3 from the first to
the second node; x for a quad the bisector of the angle between the diagonals G1 -> G3 and G4 -> G2 (QRG, CQUAD4), y = z x x.
For a skewed quad this differs from the edge G1 -> G2 by a few degrees (the swept HA144C plate: 1.3 to 7.1 deg); stresses,
``N``, ``M`` and ``Q`` are turned into these axes.  ``M`` (``Mx My Mxy``) has the Nastran sign, ``M = -integral(sigma z dz)``,
so a face with a positive ``z`` is in tension for a negative ``Mx`` (the printed MX of an upward-loaded cantilever is
negative at its root); ``N`` and ``Q`` follow the usual sign (``Q = S gamma``).  Everything is returned in SI units.
"""
from __future__ import annotations

import re

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ------------------------------------------------------------------ strains
def _tri_fields(xl, D, S):
    """Slope field ``C`` (ne,6,2,9) of the DST / DKT triangle and Allman's ``T`` (ne,12,9), as in
    :func:`flaap.io.nastran_fe.dst_bending` and :func:`flaap.structures.shell.allman_membrane`."""
    from .structures.shell import _EDGES
    ne = xl.shape[0]
    C, T = np.zeros((ne, 6, 2, 9)), np.zeros((ne, 12, 9))
    ok = np.zeros(ne, bool)
    if S is not None:
        ok = (np.abs(S).max(axis=(1, 2)) > 0) & (np.abs(np.linalg.det(D)) > 0)
    for i in range(3):
        C[:, i, 0, 3 * i + 2], C[:, i, 1, 3 * i + 1] = -1.0, 1.0
        T[:, 2 * i, 3 * i] = T[:, 2 * i + 1, 3 * i + 1] = 1.0
    for k, (i, j) in enumerate(_EDGES):
        d = xl[:, j] - xl[:, i]
        L = np.linalg.norm(d, axis=1)
        s = d / L[:, None]
        n = np.stack([s[:, 1], -s[:, 0]], 1)
        phi = np.zeros(ne)
        if ok.any():
            v = np.stack([s[:, 0] ** 2, s[:, 1] ** 2, s[:, 0] * s[:, 1]], 1)[ok]
            Ds = 1.0 / np.einsum("ea,eab,eb->e", v, np.linalg.inv(D[ok]), v)
            phi[ok] = 12.0 * Ds / (np.einsum("ea,eab,eb->e", s[ok], S[ok], s[ok]) * L[ok] ** 2)
        gi, gj = C[:, i], C[:, j]
        gs = (-(1.0 - 2.0 * phi) / (4.0 * (1.0 + phi)))[:, None] * np.einsum("ea,eaq->eq", s, gi + gj)
        gs[:, 3 * j] += 1.5 / (1.0 + phi) / L
        gs[:, 3 * i] -= 1.5 / (1.0 + phi) / L
        gn = 0.5 * np.einsum("ea,eaq->eq", n, gi + gj)
        C[:, 3 + k] = s[:, :, None] * gs[:, None, :] + n[:, :, None] * gn[:, None, :]
        m = 3 + k
        for a, f in ((i, -1.0), (j, 1.0)):
            T[:, 2 * m, 3 * a] = T[:, 2 * m + 1, 3 * a + 1] = 0.5
            T[:, 2 * m, 3 * a + 2] += f * d[:, 1] / 8.0
            T[:, 2 * m + 1, 3 * a + 2] -= f * d[:, 0] / 8.0
    return C, T


def shell_strains(X, u, D=None, S=None):
    """``(eps0, kappa, R)`` at the centroid of flat shell elements: ``X`` (ne,nn,3), nodal ``u`` (ne,nn,6) in the
    axes of ``X``; engineering shear, element frame ``R`` (rows).  ``D``, ``S``: triangle shear flexibility."""
    from .structures.plate import _jac, _shape
    from .structures.shell import _inv2, _lst_dN, local_frames, warp_links
    X, u = np.asarray(X, float), np.asarray(u, float)
    ne, nn = X.shape[:2]
    R, xl = local_frames(X)
    if nn == 4:
        W, warped = warp_links(X, R)
        if warped.any():
            u = u.copy()
            u[warped] = np.einsum("eij,ej->ei", W, u[warped].reshape(-1, 24)).reshape(-1, 4, 6)
    t = np.einsum("eab,enb->ena", R, u[:, :, :3])
    r = np.einsum("eab,enb->ena", R, u[:, :, 3:])
    if nn == 4:                                            # incompatible membrane modes: no strain at the centre
        _, dxi, deta = _shape(0.0, 0.0)
        Ji, _ = _inv2(_jac(xl, dxi, deta))
        dN = np.einsum("eab,bi->eai", Ji, np.stack([dxi, deta]))
        g = np.einsum("eai,eib->eab", dN, np.concatenate([t[:, :, :2], r[:, :, 1:2], -r[:, :, :1]], 2))
        return (np.stack([g[:, 0, 0], g[:, 1, 1], g[:, 1, 0] + g[:, 0, 1]], 1),
                np.stack([g[:, 0, 2], g[:, 1, 3], g[:, 1, 2] + g[:, 0, 3]], 1), R)
    C, T = _tri_fields(xl, D, S)
    dN, _ = _lst_dN(np.full(3, 1.0 / 3.0), xl)
    um = np.einsum("eij,ej->ei", T, np.concatenate([t[:, :, :2], r[:, :, 2:]], 2).reshape(ne, 9)).reshape(ne, 6, 2)
    gb = np.einsum("enaq,eq->ena", C, np.concatenate([t[:, :, 2:], r[:, :, :2]], 2).reshape(ne, 9))
    g, k = np.einsum("ean,enb->eab", dN, um), -np.einsum("ean,enb->eab", dN, gb)
    return _sym(g), _sym(k), R


def _sym(a):
    return np.stack([a[:, 0, 0], a[:, 1, 1], a[:, 1, 0] + a[:, 0, 1]], 1)


def quad_shear(X, u):
    """MITC4 assumed transverse shear strains ``(gamma_xz, gamma_yz)`` (ne,2) at the centre of quads, element axes
    (the tying-point interpolation of :func:`flaap.structures.shell.mitc4_bending` evaluated at xi = eta = 0)."""
    from .structures.plate import _jac, _shape, _shear_row
    from .structures.shell import _inv2, local_frames, warp_links
    X, u = np.asarray(X, float), np.asarray(u, float)
    R, xl = local_frames(X)
    W, warped = warp_links(X, R)
    if warped.any():
        u = u.copy()
        u[warped] = np.einsum("eij,ej->ei", W, u[warped].reshape(-1, 24)).reshape(-1, 4, 6)
    t = np.einsum("eab,enb->ena", R, u[:, :, :3])
    r = np.einsum("eab,enb->ena", R, u[:, :, 3:])
    d = np.stack([t[:, :, 2], r[:, :, 1], -r[:, :, 0]], 2).reshape(len(X), 12)     # w, phi_x = r_y, phi_y = -r_x
    gxi = 0.5 * (_shear_row(xl, 0.0, -1.0)[:, 0] + _shear_row(xl, 0.0, 1.0)[:, 0])
    geta = 0.5 * (_shear_row(xl, -1.0, 0.0)[:, 1] + _shear_row(xl, 1.0, 0.0)[:, 1])
    Ji, _ = _inv2(_jac(xl, *_shape(0.0, 0.0)[1:]))
    return np.einsum("eab,ebi,ei->ea", Ji, np.stack([gxi, geta], 1), d)


def solid_strains(kind, X, u):
    """Engineering strains (ne,6: xx yy zz xy yz zx) at the centroid of solids, ``u`` (ne,nn,3)."""
    from .structures import solid as so
    X = np.asarray(X, float)
    if kind == "tet4":
        dNr = np.array([[-1, 1, 0, 0], [-1, 0, 1, 0], [-1, 0, 0, 1]], float)
    elif kind == "tet10":
        dNr = so._tet10_N(np.full(4, 0.25))[1]
    elif kind == "hex8":
        dNr = so._hex_N(0.0, 0.0, 0.0)[1]
    else:
        from .io.nastran_fe import _MONO, _NAT, _mono, solid_nat_nodes
        c = np.mean(_NAT["hex" if kind.startswith("hex") else "penta"], axis=0)
        dNr = _mono(c[None], _MONO[kind])[1][0] @ np.linalg.inv(_mono(solid_nat_nodes(kind), _MONO[kind])[0])
    J = np.einsum("ai,eik->eak", dNr, X)
    dN = np.linalg.solve(J, np.broadcast_to(dNr, (X.shape[0],) + dNr.shape))
    return np.einsum("eij,ej->ei", so._B(dN), np.asarray(u, float).reshape(X.shape[0], -1))


def von_mises(s):
    """Plane stress (..,3) ``sx, sy, txy`` or full tensor (..,6) ``xx yy zz xy yz zx`` -> equivalent stress."""
    s = np.asarray(s, float)
    if s.shape[-1] == 3:
        return np.sqrt(s[..., 0] ** 2 - s[..., 0] * s[..., 1] + s[..., 1] ** 2 + 3 * s[..., 2] ** 2)
    a, b, c = s[..., 0], s[..., 1], s[..., 2]
    return np.sqrt(0.5 * ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) + 3 * (s[..., 3:] ** 2).sum(-1))


def principal(s):
    """Largest and smallest principal stress of plane stress (..,3) or of a tensor (..,6)."""
    s = np.asarray(s, float)
    if s.shape[-1] == 3:
        m, r = 0.5 * (s[..., 0] + s[..., 1]), np.hypot(0.5 * (s[..., 0] - s[..., 1]), s[..., 2])
        return m + r, m - r
    w = np.linalg.eigvalsh(s[..., [0, 3, 5, 3, 1, 4, 5, 4, 2]].reshape(s.shape[:-1] + (3, 3)))
    return w[..., 2], w[..., 0]


# ------------------------------------------------------------------ element groups
def _shell_group(kind, eid, conn, T, Q, Gs):
    f = T[:, None, None]
    return {"kind": kind, "eid": eid, "conn": conn, "T": T, "A": Q * f, "D": Q * f ** 3 / 12, "B": None, "S": Gs * f,
            "bend": np.ones(len(T)), "zo": np.zeros(len(T)), "th": np.zeros(len(T)), "pid": np.zeros(len(T), int)}


def _fe_groups(fe):
    """Element groups of a FLAAP FEModel (plate, or an FEMesh of shells / solids); SI."""
    from .structures.fem import SHELL_KINDS, _shell_mat, _solid_mat
    from .structures.shell import local_frames, material_matrices
    el = fe.elements or {}
    if "thickness" in el and "quad4" in el and "material" in el:
        q = np.asarray(el["quad4"], int)
        T = np.asarray(el["thickness"], float)[q].mean(1)
        R, _ = local_frames(fe.nodes[q])
        Q, Gs, _ = material_matrices(el["material"], R)
        return [_shell_group("quad", np.arange(1, len(q) + 1), q, T, Q, Gs)]
    out, n0 = [], 1
    for b in getattr(el.get("mesh"), "blocks", []):
        ids = np.arange(n0, n0 + b.n)
        n0 += b.n
        if b.kind in SHELL_KINDS:
            t = np.asarray(b.thickness, float)
            T = np.full(b.n, float(t)) if t.ndim == 0 else (t if t.ndim == 1 else t.mean(1))
            R, _ = local_frames(fe.nodes[b.conn])
            Q, Gs, _ = material_matrices(_shell_mat(b.material), R, b.ref_dir)
            g = _shell_group("quad" if b.kind == "quad4" else "tri", ids, b.conn, T, Q, Gs)
            if b.kind != "quad4":                                              # tri3: DKT, no shear flexibility
                g["S"] = None
        else:
            E, nu, _ = _solid_mat(b.material)
            g = {"kind": b.kind, "eid": ids, "conn": b.conn, "E": E, "nu": nu}
        out.append(g)
    return out


def element_groups(case):
    """``(groups, sections, nodes, unit)`` of the structure's FE model; ``unit`` = ``(length, stress, force, moment)``
    factors from the units of ``nodes`` to SI.  No groups: the structure has no elements with stresses."""
    nfe = case.extra.get("nastran_fe")
    if nfe is not None:
        if not nfe.stress_data:
            return [], {}, None, None
        ls, ms = float(case.values.get("length_scale", 1.0)), float(case.values.get("mass_scale", 1.0))
        return (nfe.stress_data, nfe.info.get("sections", {}), np.asarray(nfe.nodes, float),
                (ls, ms / ls, ms * ls, ms * ls * ls))
    fe = getattr(case.modal, "fe", None)
    if fe is None:
        fe = case.extra.get("fe_model")
    if fe is None or not hasattr(fe, "elements"):
        return [], {}, None, None
    return _fe_groups(fe), {}, np.asarray(fe.nodes, float), (1.0, 1.0, 1.0, 1.0)


# ------------------------------------------------------------------ recovery
def _angle(th):
    """Strain transformation (n,3,3) from the element axes to axes turned by ``th`` (engineering shear)."""
    c, s = np.cos(th), np.sin(th)
    return np.stack([np.stack([c * c, s * s, c * s], -1), np.stack([s * s, c * c, -c * s], -1),
                     np.stack([-2 * c * s, 2 * c * s, c * c - s * s], -1)], -2)


def _mul(a, x):
    return 0.0 if a is None else np.einsum("eij,ej->ei", a, x)


def _turn(a, c, s):
    """In-plane tensor (n,3) ``(xx, yy, xy)`` (tensor shear) expressed in axes turned by the angle with ``cos = c``, ``sin = s``."""
    x, y, t = a[:, 0], a[:, 1], a[:, 2]
    return np.stack([x * c * c + y * s * s + 2 * t * s * c, x * s * s + y * c * c - 2 * t * s * c,
                     (y - x) * s * c + t * (c * c - s * s)], 1)


def nastran_axes_angle(X):
    """Angle (ne,) from the element axis G1 -> G2 (:func:`flaap.structures.shell.local_frames`) to the CQUAD4 element x axis of
    Nastran: the bisector of the angle between the diagonals G1 -> G3 and G4 -> G2, in the element plane.  Triangles: 0."""
    from .structures.shell import local_frames
    X = np.asarray(X, float)
    if X.shape[1] != 4:
        return np.zeros(X.shape[0])
    _, xl = local_frames(X)
    d1, d2 = xl[:, 2] - xl[:, 0], xl[:, 1] - xl[:, 3]
    b = d1 / np.linalg.norm(d1, axis=1)[:, None] + d2 / np.linalg.norm(d2, axis=1)[:, None]
    return np.arctan2(b[:, 1], b[:, 0])


def _recover_shell(g, sections, nodes, u):
    e0, k, _ = shell_strains(nodes[g["conn"]], u[g["conn"]], g.get("D_shear", g["D"]), g["S"])
    e = e0 + g["zo"][:, None] * k                                              # section mid-plane / laminate reference
    N, M = _mul(g["A"], e) + _mul(g["B"], k), _mul(g["B"], e) + _mul(g["D"], k)
    T = g["T"]
    with np.errstate(divide="ignore", invalid="ignore"):
        bend = np.where((g["bend"] > 0)[:, None], 6 * M / (g["bend"] * T ** 2)[:, None], 0.0)
    bot, top = N / T[:, None] - bend, N / T[:, None] + bend
    plies = []
    for pid in np.unique(g["pid"]):
        lay = (sections.get(int(pid)) or {}).get("layers")
        if not lay:
            continue
        ix = np.where(g["pid"] == pid)[0]
        for j, (Q, z0, z1, ang) in enumerate(lay):
            Te = _angle(g["th"][ix] + ang)

            def sig(z, Q=Q, Te=Te):
                return np.einsum("ij,ejk,ek->ei", Q, Te, e[ix] + z * k[ix])
            back = np.swapaxes(Te, 1, 2)                                       # stresses: ply axes -> element axes
            if j == 0:
                bot[ix] = np.einsum("eij,ej->ei", back, sig(z0))
            if j == len(lay) - 1:
                top[ix] = np.einsum("eij,ej->ei", back, sig(z1))
            plies.append((ix, j + 1, sig(0.5 * (z0 + z1))))
    Q = np.full((len(T), 2), np.nan)                                           # transverse shear force per length
    if g["kind"] == "quad" and g["S"] is not None:
        Q = _mul(g["S"], quad_shear(nodes[g["conn"]], u[g["conn"]]))
    th = nastran_axes_angle(nodes[g["conn"]])                                  # output axes: the Nastran element axes
    c, s = np.cos(th), np.sin(th)
    N, bot, top, M = _turn(N, c, s), _turn(bot, c, s), _turn(top, c, s), -_turn(M, c, s)   # M: Nastran sign
    Q = np.stack([Q[:, 0] * c + Q[:, 1] * s, -Q[:, 0] * s + Q[:, 1] * c], 1)
    return {"N": N, "M": M, "Q": Q, "bottom": bot, "top": top, "plies": plies, "centre": nodes[g["conn"]].mean(1)}


def _bar(g, u, fs, ff, fm, nodes):
    """End forces of one bar from its stiffness and the extreme fibre stresses of both ends.

    End moments ``moment_1a ... moment_2b`` follow the Nastran FORCES IN BAR ELEMENTS convention (plane 1 = the
    bending moment about the element z axis, plane 2 about y, both from the section moment on a +x face; checked
    against the .f06 of CoFE 002 / 003).  ``sa1 ... sa4`` / ``sb1 ... sb4``: normal stress (axial + bending) at the
    recovery points C, D, E, F of PBAR / PBEAM at end A / B (= the SXC ... SXF of a CBEAM; the SA1 ... SA4 of a CBAR
    are the bending part only, i.e. ``sa_k - axial_stress``); ``sa_max sa_min sb_max sb_min``: extreme over the
    points of each end (SA-MAX, SA-MIN, SB-MAX, SB-MIN)."""
    a, b = g["conn"]
    f = g["K"] @ np.r_[u[a], u[b]]                         # forces on the element at its ends (basic axes)
    L = g["axes"]
    Fb, Ma, Mb = L @ f[6:9], -(L @ f[3:6]), L @ f[9:12]    # section moments on a +x face
    N = Fb[0]
    smax, smin = -np.inf, np.inf
    ends, points = {}, []
    for tag, (A, I1, I2, I12, pts), M in zip("ab", g["section"], (Ma, Mb)):
        s = s0 = np.array([N / A if A else 0.0])
        if pts is not None and len(pts) and I1 * I2 - I12 ** 2 > 0:            # sigma = N / A + cy y + cz z
            y, z = np.asarray(pts, float).T
            cy, cz = np.linalg.solve([[I1, I12], [I12, I2]], [-M[2], M[1]])
            s = s0 + cy * y + cz * z
            ends[f"s{tag}_max"], ends[f"s{tag}_min"] = s.max() * fs, s.min() * fs
            if g.get("cdef") and len(s) == 4:                                  # recovery points C, D, E, F
                ends.update({f"s{tag}{i + 1}": x * fs for i, x in enumerate(s)})
        smax, smin = max(smax, s.max()), min(smin, s.min())
        points.append(np.asarray(s) * fs)
    A0 = g["section"][0][0]
    return {"element": g["eid"], "axial_force": N * ff, "shear_1": Fb[1] * ff, "shear_2": Fb[2] * ff,
            "torque": Mb[0] * fm, "moment_1a": Ma[2] * fm, "moment_2a": -Ma[1] * fm, "moment_1b": Mb[2] * fm,
            "moment_2b": -Mb[1] * fm, "axial_stress": (N / A0 if A0 else 0.0) * fs,
            "stress_max": smax * fs, "stress_min": smin * fs, "bending_included": g["section"][0][4] is not None,
            **ends, "_points": points, "_centre": 0.5 * (nodes[a] + nodes[b]), "_nodes": np.array([a, b])}


def _panels(g, u, nodes, fs, ls):
    from .structures.plate import _jac, _shape
    from .structures.shell import _inv2, local_frames
    X = nodes[g["conn"]]
    R, xl = local_frames(X)
    _, dxi, deta = _shape(0.0, 0.0)
    Ji, _ = _inv2(_jac(xl, dxi, deta))
    dN = np.einsum("eab,bi->eai", Ji, np.stack([dxi, deta]))
    d = np.einsum("eab,enb->ena", R[:, :2], u[g["conn"]][:, :, :3])
    tau = g["G"] * (np.einsum("ei,ei->e", dN[:, 1], d[:, :, 0]) + np.einsum("ei,ei->e", dN[:, 0], d[:, :, 1]))
    return [{"element": int(e), "shear_stress": x * fs, "shear_flow": x * g["t"] * fs * ls, "_centre": c, "_nodes": n}
            for e, x, c, n in zip(g["eid"], tau, X.mean(1), g["conn"])]


def recover(groups, sections, nodes, u, unit=(1.0, 1.0, 1.0, 1.0)) -> dict:
    """Element results of the nodal displacements ``u`` (Nn,6) (units of ``nodes``): lists of records for the result
    tables ``shells``, ``plies``, ``bars``, ``rods``, ``panels``, ``solids`` in SI units (positions ``_centre`` and
    node rows ``_nodes`` stay in the units of ``nodes``)."""
    ls, fs, ff, fm = unit
    out = {k: [] for k in ("shells", "plies", "bars", "rods", "panels", "solids")}
    for g in groups:
        kind = g["kind"]
        if kind in ("quad", "tri"):
            r = _recover_shell(g, sections, nodes, u)
            vb, vt = von_mises(r["bottom"]) * fs, von_mises(r["top"]) * fs
            p = [principal(r[f] * fs) for f in ("bottom", "top")]
            hi, lo = np.maximum(p[0][0], p[1][0]), np.minimum(p[0][1], p[1][1])
            for i, e in enumerate(g["eid"]):
                out["shells"].append({
                    "element": int(e), "von_mises": max(vb[i], vt[i]), "von_mises_bottom": vb[i], "von_mises_top": vt[i],
                    "principal_max": hi[i], "principal_min": lo[i],
                    **{f"{c}_{f}": r[f][i, j] * fs for f in ("bottom", "top") for j, c in enumerate(("sx", "sy", "txy"))},
                    **{c: r["N"][i, j] * fs * ls for j, c in enumerate(("Nx", "Ny", "Nxy"))},
                    **{c: r["M"][i, j] * ff for j, c in enumerate(("Mx", "My", "Mxy"))},
                    **({} if np.isnan(r["Q"][i, 0]) else {c: r["Q"][i, j] * fs * ls for j, c in enumerate(("Qx", "Qy"))}),
                    "_centre": r["centre"][i], "_nodes": g["conn"][i]})
            for ix, ply, s in r["plies"]:
                out["plies"] += [{"element": int(g["eid"][i]), "ply": ply, "s1": a[0] * fs, "s2": a[1] * fs,
                                  "t12": a[2] * fs} for i, a in zip(ix, s)]
        elif kind == "bar":
            out["bars"].append(_bar(g, u, fs, ff, fm, nodes))
        elif kind == "rod":
            a, b = g["conn"]
            ax = nodes[b] - nodes[a]
            L = float(np.linalg.norm(ax))
            N = g["EA"] / L * float((u[b, :3] - u[a, :3]) @ ax) / L
            tq = g["GJ"] / L * float((u[b, 3:] - u[a, 3:]) @ ax) / L
            out["rods"].append({"element": g["eid"], "axial_force": N * ff, "torque": tq * fm,
                                "axial_stress": N / g["A"] * fs if g["A"] else 0.0,
                                "_centre": 0.5 * (nodes[a] + nodes[b]), "_nodes": np.array([a, b])})
        elif kind == "shear":
            out["panels"] += _panels(g, u, nodes, fs, ls)
        else:
            from .structures.solid import iso_D
            X = nodes[g["conn"]]
            s = solid_strains(kind, X, u[g["conn"]][:, :, :3]) @ iso_D(g["E"], g["nu"]).T * fs
            vm, (hi, lo) = von_mises(s), principal(s)
            out["solids"] += [{"element": int(e), "von_mises": vm[i], "principal_max": hi[i], "principal_min": lo[i],
                               **{c: s[i, j] for j, c in enumerate(("sx", "sy", "sz", "txy", "tyz", "tzx"))},
                               "_centre": X[i].mean(0), "_nodes": g["conn"][i]} for i, e in enumerate(g["eid"])]
    return out


# ------------------------------------------------------------------ static solution
def _inertia_relief(case, nm):
    """Factored stiffness, independent-DOF transformation and admissible rigid motions of a free-flying FE model."""
    from scipy.linalg import qr

    from .maneuver import rigid_transform
    nodes = np.asarray(nm.nodes, float)
    R = np.asarray(nm._to0(rigid_transform(nodes, nodes.mean(0)).reshape(-1, 6)))
    nfe = case.extra.get("nastran_fe")
    if nfe is not None:                                    # MPC / rigid elements: u = T z
        ls = float(case.values.get("length_scale", 1.0))
        Tf = (sp.diags(np.tile([1.0, 1, 1, 1 / ls, 1 / ls, 1 / ls], nm.nn)) @ nfe.T[:, nfe.free]).tocsc()
    else:
        K = sp.csr_matrix(nm.K0)
        Tf = sp.identity(K.shape[0], format="csc")[:, np.where(nm.keep & (np.abs(K.diagonal()) > 0))[0]]
    live = np.asarray(abs(Tf).sum(1)).ravel() > 0
    Z = np.column_stack([spla.lsqr(Tf, R[:, i], atol=1e-13, btol=1e-13, iter_lim=4000)[0] for i in range(6)])
    size = np.linalg.norm(R, axis=0)
    E = np.where((live | ~nm.keep)[:, None], R - Tf @ Z, 0.0)                  # motions the supports refuse
    _, s, Vt = np.linalg.svd(E / size)
    n = Vt[s < 1e-6].T
    if n.shape[1] == 0:
        raise ValueError("the model is not free, but no static solution is available")
    Z = Z @ (n / size[:, None])
    hold = qr(Z.T, mode="economic", pivoting=True)[2][:n.shape[1]]             # statically determinate supports
    free = np.setdiff1d(np.arange(Tf.shape[1]), hold)
    Kr = (Tf.T @ sp.csr_matrix(nm.K0) @ Tf).tocsc()
    return {"Tf": Tf, "free": free, "Rr": Tf @ Z, "lu": spla.splu(Kr[free][:, free].tocsc())}


def static_displacement(case, nm, F):
    """``(u, info)``: displacements (Nn,6) in the structure's own axes (SI) under the nodal loads ``F`` (Nn,6) in the
    aerodynamic axes.  ``info``: ``method``, ``unbalanced`` (share of the load balanced by inertia relief)."""
    F = np.asarray(F, float).reshape(-1)
    if not nm.free_free:
        if nm.solver is None:
            raise ValueError(nm.solver_note or "no static solution of this structure")
        return np.asarray(nm._to0(nm.solver(F))).reshape(-1, 6), {"method": "restrained static solution",
                                                                  "unbalanced": 0.0}
    if "inertia_relief" not in case.extra:
        case.extra["inertia_relief"] = _inertia_relief(case, nm)
    c = case.extra["inertia_relief"]
    F0, Rr = np.asarray(nm._to0(F)).reshape(-1), c["Rr"]
    F0 = F0 * nm.keep
    MR = nm.M0 @ Rr
    G = Rr.T @ F0
    P = F0 - MR @ np.linalg.solve(Rr.T @ MR, G)
    z = np.zeros(c["Tf"].shape[1])
    z[c["free"]] = c["lu"].solve((c["Tf"].T @ P)[c["free"]])
    # resultant left by the trim: forces against the load, moments against the load times the model size
    nodes = np.asarray(nm.nodes, float)
    f, r = np.asarray(nm._from0(F0 - P)).reshape(-1, 6), nodes - nodes.mean(0)
    net = np.r_[f[:, :3].sum(0), (f[:, 3:] + np.cross(r, f[:, :3])).sum(0)]
    load = max(float(np.abs(F.reshape(-1, 6)[:, :3]).sum()), 1e-300)
    share = np.abs(net) / (load * np.r_[1.0, 1.0, 1.0, np.full(3, max(np.ptp(nodes, axis=0).max() / 2, 1e-300))])
    return np.asarray(c["Tf"] @ z).reshape(-1, 6), {
        "method": "inertia relief (free-flying model)", "rigid_motions": int(Rr.shape[1]),
        "unbalanced": float(share.max()),
        "directions": [n for n, x in zip(("x force", "y force", "z force", "rolling moment", "pitching moment",
                                          "yawing moment"), share) if x > 0.02]}


# ------------------------------------------------------------------ route output
_STRESS = {"shells": "von_mises", "solids": "von_mises", "rods": "axial_stress", "panels": "shear_stress"}
_PLY_NORMAL = re.compile(r"^ply\d+_s[12]$")
GROUP_WORDS = {"shells": "shell", "solids": "solid", "bars": "bar / beam", "rods": "rod", "panels": "shear panel",
               "layers": "composite ply", "points": "named stress", "quantities": "named result"}


def _size(group, r) -> float:
    """Stress that ranks an element: von Mises, the extreme fibre stress of a bar, the axial / shear stress."""
    if group == "bars":
        return max(abs(r["stress_max"]), abs(r["stress_min"]))
    if group == "layers":
        return max(abs(x) for k, x in r.items() if _PLY_NORMAL.match(k))
    if group in ("points", "quantities"):
        return abs(r["value"])
    return abs(r[_STRESS[group]])


def _short(x):
    return x if isinstance(x, (int, str, bool)) else (bool(x) if isinstance(x, np.bool_) else float(f"{float(x):.7g}"))


def write_element_stress(out, case, nm, F, kind: str, v, solved=None, name: str = "element_stress",
                         note: str | None = None, records=None, more=None) -> dict | None:
    """``element_stress.txt``, ``figures/element_stress.png`` and the summary ``element_stress`` of the nodal loads
    ``F`` (aerodynamic axes, SI).  ``solved``: ``(u, info)`` of a solution made elsewhere (displacements (Nn,6) in the
    structure's axes, SI; ``info`` with ``method`` and ``unbalanced``), then ``F`` is not used (``model modal``,
    ``mode static``).  ``name``: file name and summary key; another name (the sides of ``trim_other_half``) does not repeat
    the notices of the first file.  The solution is kept in ``case.extra["stress_solution"]``.  ``records``: results in the
    form of :func:`recover` made elsewhere (:mod:`flaap.stress_history`), with ``solved = (None, info)`` and ``more``
    entries for the head of the file."""
    from .notices import warn
    from .structures.transform import transform_points
    ms = case.extra.get("mode_stress")                     # stresses of imported modes (flaap.stress_history)
    groups, sections, nodes, unit = element_groups(case) if ms is None else ([], {}, None, (1.0,) * 4)
    if ms is not None and records is None:
        raise ValueError("the stresses of imported modes come from flaap.stress_history.steady")
    if ms is None and (not groups or nm is None):
        warn("element_stress: this structure has no finite elements with stresses (it needs a Nastran bulk deck, the "
             "plate, or a shell / solid mesh); no stresses written")
        return None
    if ms is None and nm.mass_factor != 1.0:
        warn("element_stress: not available for a full-span structure with a half aerodynamic model (the loads act on "
             "one half only); no stresses written")
        return None
    u, info = static_displacement(case, nm, F) if solved is None else solved
    ls = unit[0]
    if records is None:
        case.extra["stress_solution"] = (u, info)
        res = recover(groups, sections, nodes, u * np.array([1 / ls, 1 / ls, 1 / ls, 1, 1, 1]), unit)
    else:
        res = records
    T = case.extra.get("transform")
    allow = v.get("stress_allowable")
    worst = {}
    data = {"case": kind, "solution": info["method"], "unbalanced_load_share": info["unbalanced"],
            "axes_note": "element results in the axes and signs of the program that wrote them" if ms is not None else "shell element axes as in Nastran (CTRIA3: x from G1 to G2; CQUAD4: x bisects the diagonals), z the "
                         "element normal; bottom / top = the -z / +z face; stresses in Pa, shell resultants in N/m (N, Q) and N "
                         "(M, Nastran sign: M = -integral sigma z dz); bars in their own axes"}
    if note:
        data["side_note"] = note
    data.update(more or {})
    draw = []
    for k, rows in res.items():
        if not rows:
            continue
        if k != "plies":
            at = [x for x in rows if "_centre" in x]                           # imported results may have no position
            c = np.array([x.pop("_centre") for x in at]).reshape(-1, 3) * ls
            c = c if T is None or T.identity else transform_points(c, T)
            for x in rows:
                x.pop("_points", None)
            for x, p in zip(at, c):
                draw.append((k, x.pop("_nodes"), _size(k, x)))
                x.update(x=p[0], y=p[1], z=p[2])
        data[k] = [{a: _short(b) for a, b in x.items()} for x in rows]
        if k != "plies":
            w = max(data[k], key=lambda x, k=k: _size(k, x))
            worst[k] = {"element": w["element"], "stress": _size(k, w),
                        **{a: w[a] for a in ("x", "y", "z", "t", "run") if a in w}}
            if allow and k != "quantities":
                worst[k]["margin"] = float(f"{float(allow) / max(_size(k, w), 1e-300) - 1:.6g}")
    other = worst.pop("quantities", None)                  # forces and moments: no stress
    if not worst:
        worst = {"quantities": other}
    data["critical"] = [{"group": k, **w} for k, w in worst.items()]
    out.data(name, data, "element_stress", f"Element stresses of the {kind}")
    top = max(worst, key=lambda k: worst[k]["stress"])
    s = {"file": f"{name}.txt", "max_stress": worst[top]["stress"], "critical_group": GROUP_WORDS[top],
         "critical_element": worst[top]["element"],
         **({} if u is None else {"max_displacement": _short(np.linalg.norm(u[:, :3], axis=1).max())}),
         "solution": info["method"], "unbalanced_load_share": float(f"{info['unbalanced']:.3g}"), "groups": worst}
    if allow:
        s["stress_allowable"] = float(allow)
        s["margin_of_safety"] = min((w["margin"] for w in worst.values() if "margin" in w), default=None)
    out.summary[name] = s
    out.log(f"  element stresses{'' if name == 'element_stress' else ' of the ' + kind} ({info['method']}): " + "; ".join(
        f"{GROUP_WORDS[k]} max {w['stress'] / 1e6:.5g} MPa in " + ("" if k == "points" else "element ") + str(w["element"])
        if k != "quantities" else f"largest {w['element']} {w['stress']:.5g}" for k, w in worst.items())
        + (f"; margin of safety {s['margin_of_safety']:.3g}" if s.get("margin_of_safety") is not None else ""))
    if name != "element_stress":
        if v.get("plots", True) and draw:
            _figure(out, nm, draw, kind, name)
        return s
    if info["unbalanced"] > 0.02:
        warn(f"element_stress: {'the trim leaves' if records is None else 'the loads of the response leave'} the {', '.join(info['directions'])} of the model unbalanced (up to "
             f"{100 * info['unbalanced']:.2g} % of the load); it is carried by rigid-body inertia, so the stresses are those "
             "of an accelerating body. On a half model hold the symmetry plane in the structure; otherwise add the "
             "motion to rigid_body_axes")
    if any(not x["bending_included"] for x in res.get("bars", ())):
        warn("element_stress: some bars have no stress recovery points (PBAR / PBEAM fields C1 ... F2 blank, or an "
             "offset neutral axis); only the axial stress is given for them")
    if v.get("plots", True) and draw:
        _figure(out, nm, draw, kind)
    return s


def _figure(out, nm, draw, kind, name="element_stress"):
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import LineCollection, PolyCollection

    from .launcher.runner import _plt
    plt = _plt()
    P = np.asarray(nm.nodes, float)
    fig, ax = plt.subplots(figsize=(8, 5))
    poly, pv, pz, seg, sv = [], [], [], [], []
    for k, n, s in draw:
        if k in ("bars", "rods"):
            seg.append(P[n, :2])
            sv.append(s)
        else:
            poly.append(P[n[:4], :2])
            pv.append(s)
            pz.append(P[n, 2].mean())
    norm = plt.Normalize(0.0, max(pv + sv) / 1e6 or 1.0)
    if poly:
        o = np.argsort(pz, kind="stable")                  # upper skin on top
        ax.add_collection(PolyCollection([poly[i] for i in o], array=np.array(pv)[o] / 1e6, cmap="viridis", norm=norm,
                                         edgecolor="none"))
    if seg:
        ax.add_collection(LineCollection(seg, array=np.array(sv) / 1e6, cmap="viridis", norm=norm, linewidth=2.0))
    ax.autoscale()
    ax.set_aspect("equal")
    fig.colorbar(ScalarMappable(norm, "viridis"), ax=ax, label="stress [MPa] (bars: extreme fibre)")
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_title(f"Element stress (von Mises), {kind}")
    out.savefig(fig, f"{name}.png", "Element stresses (plan view)" if name == "element_stress" else
                f"Element stresses of the {kind} (plan view)")
