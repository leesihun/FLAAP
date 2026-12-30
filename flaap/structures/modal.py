"""Structural models in modal form.

Two containers are used by every analysis module:

``FEModel``
    finite-element model with 6 DOF per node (ux, uy, uz, rx, ry, rz),
    sparse/dense ``K`` and ``M`` and a list of constrained DOFs.  It can
    compute normal modes and supplies the mass matrix for inertial loads
    (summation-of-forces) and root reactions (mode-displacement loads).

``ModalModel``
    the reduced model used by flutter / gust / trim: natural frequencies,
    generalized masses, modal damping and mode shapes at the structural
    nodes (translations and rotations).  Legacy FLAAP modal input files
    (``M_K.txt`` + ``MODESHAPE_input.txt``) and Nastran ``.f06`` eigenvector
    output are read into this container (see :mod:`flaap.io`).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla


@dataclass
class FEModel:
    nodes: np.ndarray                    # (Nn,3)
    K: object                            # (6Nn,6Nn) dense or sparse
    M: object
    fixed: np.ndarray = field(default_factory=lambda: np.zeros(0, int))  # constrained DOFs
    name: str = "fe"
    elements: dict = field(default_factory=dict)  # optional info (for plotting)
    # rigid-body modes the free DOFs carry by design (a free flat plate: w, rx, ry = 3): that many near-zero
    # modes are reported as a free-flying notice, not as a mechanism
    rigid_modes: int | None = None

    @property
    def ndof(self) -> int:
        return 6 * self.nodes.shape[0]

    def free_dofs(self) -> np.ndarray:
        mask = np.ones(self.ndof, bool)
        mask[self.fixed] = False
        # also drop DOFs with no stiffness and no mass (e.g. unused drilling)
        Kd = self.K.diagonal() if sp.issparse(self.K) else np.diag(self.K)
        Md = self.M.diagonal() if sp.issparse(self.M) else np.diag(self.M)
        mask &= (np.abs(Kd) > 0) | (np.abs(Md) > 0)
        return np.where(mask)[0]

    def modes(self, n: int, name: str | None = None, damping: float = 0.0) -> "ModalModel":
        free = self.free_dofs()
        K = self.K[free][:, free] if not sp.issparse(self.K) else self.K.tocsr()[free][:, free]
        M = self.M[free][:, free] if not sp.issparse(self.M) else self.M.tocsr()[free][:, free]
        n = clip_mode_count(n, free.size, name or self.name)
        if sp.issparse(K) and K.shape[0] > 400 and n < K.shape[0] - 1:
            w2, v = eigsh_det(K.tocsc(), n, M.tocsc(), sigma=0.0)
        else:
            Kd = K.toarray() if sp.issparse(K) else K
            Md = M.toarray() if sp.issparse(M) else M
            w2, v = dense_eigh(Kd, Md, n, sigma=0.0 if self.fixed.size else -1.0)
        order = np.argsort(w2)
        w2, v = w2[order], v[:, order]
        full = np.zeros((self.ndof, n))
        full[free] = v
        Mfull = self.M
        gm = np.einsum("in,in->n", full, (Mfull @ full))
        # mass-normalise
        full /= np.sqrt(gm)
        full = canonical_mode_signs(full)
        check_eigenvalues(w2, constrained=self.fixed.size > 0, name=name or self.name,
                          free_flying=self.rigid_modes)
        omega = np.sqrt(np.maximum(w2, 0.0))
        return ModalModel.from_dof_vectors(self.nodes, full, omega, np.ones(n),
                                           damping=np.full(n, damping), fe=self,
                                           name=name or self.name)


def eigsh_det(K, k: int, M, sigma: float):
    """``scipy.sparse.linalg.eigsh(K, k, M, sigma, which="LM")`` with a fixed start vector.

    Without ``v0`` ARPACK draws a random start vector that differs from call to call in one process, so the
    mode signs (and the basis inside repeated eigenvalues) changed between two identical calls and a GAF table
    saved by one call was refused for the next.  One fixed-seed vector makes every call reproducible."""
    n = K.shape[0]
    v0 = np.random.RandomState(20240611).uniform(-1.0, 1.0, n)
    return spla.eigsh(K, k=k, M=M, sigma=sigma, which="LM", v0=v0)


def canonical_mode_signs(full, tol: float = 1e-6):
    """Sign rule for mode shapes ``full`` (6 DOF per node, one column per mode), applied in place of the
    arbitrary eigensolver sign: the largest translation component is positive.  Symmetric structures give
    ties (the two tip corners of a torsion mode agree to ~1e-12), so the first DOF within ``tol`` of the maximum
    is used (lowest index); the sign then does not depend on round-off of the eigensolver.  Returns the
    sign-fixed array (``full`` is modified and returned)."""
    full = np.asarray(full)
    nm = full.shape[1]
    tr = full.reshape(-1, 6, nm)[:, :3, :].reshape(-1, nm)
    atr = np.abs(tr)
    pick = np.argmax(atr >= (1.0 - tol) * atr.max(axis=0), axis=0)
    sgn = np.sign(tr[pick, np.arange(nm)])
    full *= np.where(sgn == 0, 1.0, sgn)
    return full


# mass-diagonal spread above which the Cholesky factor of M swamps the low modes (thin plates / shells:
# translational mass ~ rho h, rotary inertia ~ rho h^3 / 12, i.e. a spread ~ 12 / h^2)
_MASS_SPREAD_MAX = 1e8


def dense_eigh(K, M, n: int, sigma: float = 0.0):
    """Lowest ``n`` eigenpairs of the dense pencil (K, M).

    ``scipy.linalg.eigh(K, M)`` reduces the problem with the Cholesky factor of M.  When the mass diagonal
    spans many decades (an MITC4 plate with a / h >~ 1e4: rotary inertia rho h^3 / 12 next to rho h) that
    reduction loses the low modes to round-off - they came out 5 % off at h = 1e-4 and as omega^2 < 0
    (reported as 0 Hz) at h = 1e-5 on a 1 m plate.  Such pencils are solved in shift-invert form instead,
    ``M v = mu (K - sigma M) v`` with ``omega^2 = sigma + 1 / mu`` (what the sparse ``eigsh(sigma=...)``
    path does), which only factorises the stiffness.  Other models keep the direct solution unchanged."""
    N = K.shape[0]
    md = np.abs(np.diag(M))
    pos = md[md > 0]
    if pos.size and pos.max() / pos.min() > _MASS_SPREAD_MAX:
        for sg in (sigma, -1.0, -1e3 * max(float(np.max(np.abs(np.diag(K)))) / max(pos.max(), 1e-300), 1.0)):
            try:
                mu, v = sla.eigh(M, K - sg * M, subset_by_index=[N - n, N - 1])
            except (np.linalg.LinAlgError, ValueError):
                continue
            if np.all(mu > 0):
                return sg + 1.0 / mu, v
    return sla.eigh(K, M, subset_by_index=[0, n - 1])


def clip_mode_count(n: int, n_free: int, name: str = "fe") -> int:
    """``n`` modes requested from a model with ``n_free`` free DOFs: more than ``n_free`` do not exist.  The
    count is clipped with a :class:`~flaap.notices.FlaapWarning` (the launcher writes it to results.txt)
    instead of the eigensolver's 'Requested eigenvalue indices are not valid'."""
    n = int(n)
    if n < 1:
        raise ValueError(f"{name}: nmodes {n}: request at least 1 mode")
    if n_free < 1:
        raise ValueError(f"{name}: the model has no free degree of freedom (everything is clamped or has no "
                         "stiffness / mass) - check the boundary conditions")
    if n > n_free:
        from ..notices import warn
        warn(f"nmodes {n} requested but the structural model '{name}' has only {n_free} free DOFs: "
             f"{n_free} modes computed (n_modes_returned = {n_free}).  Lower nmodes or refine the mesh",
             stacklevel=3)
        note_mode_count(n, n_free)
        return n_free
    return n


# (requested, returned) of the last clipped mode count; the launcher reads it into results.txt
MODE_COUNT_NOTES: list = []


def note_mode_count(requested: int, returned: int):
    MODE_COUNT_NOTES.append((int(requested), int(returned)))


def check_eigenvalues(w2, constrained: bool, name: str = "fe", rigid_rel: float = 1e-8,
                      free_flying: int | None = None):
    """Warn about eigenvalues that do not belong to a sound model: omega^2 < 0 (K not positive semi-definite:
    bad material, negative thickness, round-off), or, in a constrained model, modes with omega^2 ~ 0 (a
    mechanism or stiffness lost to round-off: such a mode is reported as 0 Hz).  ``free_flying``: the number
    of rigid-body modes the model has by design (a free-flying / free-free model whose constraints only remove
    other DOFs); exactly that many near-zero modes give a notice instead of the mechanism warning."""
    w2 = np.asarray(w2, float)
    if w2.size == 0:
        return
    top = float(np.max(np.abs(w2)))
    if not np.isfinite(top) or top <= 0.0:
        from ..notices import warn
        warn(f"structural model '{name}': all {w2.size} eigenvalues are 0 or not finite - the stiffness "
             "matrix carries no stiffness (check the material, thickness and units)", stacklevel=3)
        return
    neg = w2 < -1e-6 * top
    if neg.any():
        from ..notices import warn
        idx = np.where(neg)[0]
        warn(f"structural model '{name}': {idx.size} mode(s) (mode {', '.join(str(i + 1) for i in idx[:6])}) have "
             f"omega^2 < 0 (lowest {w2.min():.4g} (rad/s)^2): the stiffness matrix is not positive semi-definite - "
             "check the material (E, nu), thickness and units; these modes are reported as 0 Hz", stacklevel=3)
    if constrained:
        small = (~neg) & (np.abs(w2) <= rigid_rel * max(top, 1.0))
        if small.any():
            from ..notices import warn
            idx = np.where(small)[0]
            if free_flying is not None and idx.size == int(free_flying):
                warn(f"structural model '{name}': {idx.size} rigid-body modes (free-flying model; mode "
                     f"{', '.join(str(i + 1) for i in idx[:6])})", notice=True, stacklevel=3)
                return
            warn(f"structural model '{name}' is constrained but {idx.size} mode(s) (mode "
                 f"{', '.join(str(i + 1) for i in idx[:6])}) have omega^2 ~ 0 (f < "
                 f"{np.sqrt(rigid_rel * max(top, 1.0)) / (2 * np.pi):.3g} Hz): a mechanism (insufficient clamp) "
                 "or stiffness lost to round-off (an extremely thin plate / shell, or a unit error such as "
                 "thickness in mm with lengths in m)", stacklevel=3)


def mode_parity(nodes, shapes, tol: float = 1e-3):
    """Symmetry of each mode about the plane y = 0 of a full-span model.

    Returns ``(parity, purity, matched)``: ``parity`` (nm,) of 'sym' / 'anti', ``purity`` (nm,) =
    1 - |minor part| / |major part| (1 = exactly (anti)symmetric) and ``matched`` = fraction of the nodes
    that have a mirror node within ``tol`` x model size (about 0 for a half model: then the parity means
    nothing).  Symmetric motion: u_x(-y) = u_x, u_y(-y) = -u_y, u_z(-y) = u_z."""
    from scipy.spatial import cKDTree
    X = np.asarray(nodes, float)
    nm = shapes.shape[2]
    if X.shape[0] < 4:
        return np.array(["sym"] * nm), np.zeros(nm), 0.0
    d, j = cKDTree(X).query(X * [1.0, -1.0, 1.0])
    ok = d < tol * max(float(np.ptp(X, axis=0).max()), 1e-12)
    ok &= np.abs(X[:, 1]) > tol * max(float(np.ptp(X[:, 1])), 1e-12)     # nodes on y = 0 decide nothing
    par, pur = [], []
    for i in range(nm):
        u = shapes[:, :3, i]
        um = u[j] * [1.0, -1.0, 1.0]
        s = float(np.linalg.norm((u + um)[ok]))
        a = float(np.linalg.norm((u - um)[ok]))
        par.append("sym" if s >= a else "anti")
        pur.append(1.0 - min(s, a) / max(s, a, 1e-300))
    return np.array(par), np.array(pur), float(ok.mean())


def separate_mirror_pairs(modal, rel: float = 1e-5):
    """``(modal, labels)``: modes of equal frequency (within ``rel``) that mix symmetric and antisymmetric motion are
    turned into a symmetric and an antisymmetric one; ``labels`` are the modes changed.

    Two halves that do not feel each other (both clamped at y = 0) have every frequency twice, and an eigenvalue
    solver returns any combination of the two shapes.  In the mass-normalized basis U of such a group the mirror
    image is ``R U = U P`` with P symmetric and orthogonal; its eigenvectors (+1 symmetric, -1 antisymmetric) give
    the new shapes, with unchanged frequencies and generalized masses.  A group whose mirror image is not in its own
    span (partner not among the modes, model not symmetric) is left alone."""
    from dataclasses import replace

    from scipy.spatial import cKDTree
    nm = modal.nmodes
    par, pur, matched = mode_parity(modal.nodes, modal.shapes)
    if matched < 0.5 or nm < 2 or np.all(pur > 0.98):
        return modal, []
    X = np.asarray(modal.nodes, float)
    tree, tol = cKDTree(X), 1e-3 * max(float(np.ptp(X, axis=0).max()), 1e-12)
    d, j = tree.query(X * [1.0, -1.0, 1.0])
    twin = tree.query(X, k=2)[0][:, 1] < tol                   # coincident nodes: their mirror node is ambiguous
    ok = (d < tol) & (np.abs(X[:, 1]) > tol) & ~twin & ~twin[j]
    if ok.mean() < 0.3:
        return modal, []
    mirror = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0])[None, :, None]
    T, changed, w = np.eye(nm), [], modal.omega
    i = 0
    while i < nm:
        e = i + 1
        while e < nm and abs(w[e] - w[i]) <= rel * max(abs(w[e]), abs(w[i])):
            e += 1
        g = np.arange(i, e)
        i = e
        if g.size < 2 or np.all(pur[g] > 0.98) or np.ptp(modal.damping[g]) > 1e-12:
            continue
        r = np.sqrt(modal.gen_mass[g])
        U = modal.shapes[:, :, g] / r
        A, RA = U[ok].reshape(-1, g.size), (U[j] * mirror)[ok].reshape(-1, g.size)
        P = np.linalg.lstsq(A, RA, rcond=None)[0]
        if np.linalg.norm(A @ P - RA) > 0.02 * np.linalg.norm(RA):
            continue
        lam, W = np.linalg.eigh(0.5 * (P + P.T))
        if np.any(np.abs(np.abs(lam) - 1.0) > 0.02):
            continue
        W = W[:, ::-1]                                         # symmetric ones first
        T[np.ix_(g, g)] = W / r[:, None] * r[None, :]
        changed += [modal.labels[k] if modal.labels else f"mode {k + 1}" for k in g]
    if not changed:
        return modal, []
    vis = modal.viscous
    return replace(modal, shapes=np.asarray(modal.shapes) @ T, viscous=None if vis is None else T.T @ vis @ T), changed


@dataclass
class ModalModel:
    nodes: np.ndarray            # (Nn,3) structural grid (aero frame)
    shapes: np.ndarray           # (Nn,6,nm)  ux,uy,uz,rx,ry,rz per mode
    omega: np.ndarray            # (nm,) natural circular frequencies [rad/s]
    gen_mass: np.ndarray         # (nm,)
    damping: np.ndarray | None = None   # (nm,) structural damping ratio zeta
    fe: FEModel | None = None
    name: str = "modal"
    labels: list[str] | None = None
    node_ids: np.ndarray | None = None  # (Nn,) original grid ids (Nastran import), for spline sets
    # (nm, nm) modal viscous damping of physical damper elements, B_hh = Phi^T B Phi (Nastran CDAMP1/2, CVISC,
    # PBUSH B of a deck solved here), added to the modal ratios in C(); None = no dampers
    viscous: np.ndarray | None = None

    def __post_init__(self):
        self.omega = np.asarray(self.omega, float)
        self.gen_mass = np.asarray(self.gen_mass, float)
        if self.damping is None:
            self.damping = np.zeros_like(self.omega)
        self.damping = np.asarray(self.damping, float)
        if self.viscous is not None:
            self.viscous = np.asarray(self.viscous, float).reshape(self.omega.size, self.omega.size)

    # ------------------------------------------------------------------
    @classmethod
    def from_dof_vectors(cls, nodes, vecs, omega, gen_mass, **kw):
        nn = nodes.shape[0]
        sh = vecs.reshape(nn, 6, -1)
        return cls(np.asarray(nodes, float), sh, omega, gen_mass, **kw)

    @property
    def nmodes(self) -> int:
        return self.omega.size

    @property
    def freq_hz(self) -> np.ndarray:
        return self.omega / (2 * np.pi)

    @property
    def M(self) -> np.ndarray:
        return np.diag(self.gen_mass)

    @property
    def K(self) -> np.ndarray:
        return np.diag(self.gen_mass * self.omega ** 2)

    def C(self) -> np.ndarray:
        """Viscous modal damping matrix ``2 zeta w m`` (diagonal) plus the modal matrix of the physical dampers
        (:attr:`viscous`, full) when the model has any."""
        C = np.diag(2 * self.damping * self.omega * self.gen_mass)
        return C if self.viscous is None else C + self.viscous

    def dof_vectors(self) -> np.ndarray:
        return self.shapes.reshape(-1, self.nmodes)

    def select(self, idx) -> "ModalModel":
        idx = np.atleast_1d(idx)
        return ModalModel(self.nodes, self.shapes[:, :, idx], self.omega[idx],
                          self.gen_mass[idx], self.damping[idx], self.fe, self.name,
                          [self.labels[i] for i in idx] if self.labels else None, self.node_ids,
                          None if self.viscous is None else self.viscous[np.ix_(idx, idx)])

    def uz(self) -> np.ndarray:
        return self.shapes[:, 2, :]

    def table(self) -> str:
        lines = [" mode   f [Hz]     w [rad/s]   gen.mass     zeta"]
        for i in range(self.nmodes):
            lines.append(f"{i + 1:5d} {self.freq_hz[i]:10.4f} {self.omega[i]:11.4f} "
                         f"{self.gen_mass[i]:11.4e} {self.damping[i]:8.4f}")
        return "\n".join(lines)


def rigid_body_shapes(nodes: np.ndarray, ref: np.ndarray, kinds=("plunge", "pitch")) -> np.ndarray:
    """Rigid-body DOF vectors (Nn,6,nr) about point ``ref``.

    ``plunge`` = +z translation, ``pitch`` = nose-up rotation about +y
    (h = -(x - x_ref) theta), ``roll`` = rotation about +x (right wing up)
    """
    nodes = np.asarray(nodes, float)
    d = nodes - np.asarray(ref, float)[None, :]
    out = []
    for k in kinds:
        s = np.zeros((nodes.shape[0], 6))
        if k == "plunge":
            s[:, 2] = 1.0
        elif k == "pitch":
            # nose-up rotation theta about -y?  use h = -(x-xref)*theta, ry = -theta? keep
            # FE convention ry positive = rotation about +y => uz = -x*ry; nose-up = +ry
            s[:, 2] = -d[:, 0]
            s[:, 0] = d[:, 2]
            s[:, 4] = 1.0
        elif k == "roll":
            s[:, 2] = d[:, 1]
            s[:, 1] = -d[:, 2]
            s[:, 3] = 1.0
        elif k == "surge":
            s[:, 0] = 1.0
        else:
            raise ValueError(k)
        out.append(s)
    return np.stack(out, axis=2)
