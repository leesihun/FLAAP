"""Ground vibration test (GVT) against the finite-element modes: correlation and model updating.

Correlation (:func:`correlate`)
    The test modes are measured at a few points, in some directions.  Every test point takes the motion of the
    nearest FE node plus the rigid offset ``u = u_n + theta_n x d``; a direction that is zero in every test mode
    counts as not measured and is left out.  Both shape sets are compared by the modal assurance criterion

        MAC_ij = |phi_i^T psi_j|^2 / ((phi_i^T phi_i) (psi_j^T psi_j))

    and test and FE modes are paired one to one so that the sum of the MAC values is largest; a pair below
    ``min_mac`` is not a pair.  :func:`comac` gives the same measure per test point over the paired modes (a low
    value points at a wrong sensor or a local modelling error).

    Rotations (``dofs="measured"``, launcher key ``mac_dofs``): when the test file carries rotations (a Nastran or
    FLAAP modes file: rx, ry, rz) and the FE modes have them, the measured rotations join the vectors, times the
    reference length ``L`` = RMS distance of the test points from their centroid (a rigid rotation then weighs like
    the translations it causes), so that the torsion of a beam whose nodes lie on one line has a shape.  Test data
    with translations only (a GVT) give exactly the translation-only MAC.  ``dofs="translations"`` forces it.

    Degenerate modes (``degenerate_tol``, relative frequency spread of a group): two test modes of (nearly) the same
    frequency span a plane in which any basis is a valid pair of modes, so their single MAC values say little.  Such a
    group is compared with a group of FE modes as subspaces: the cosines of the principal angles (SVD of
    ``Q_test^T Q_fe``, orthonormal bases over the measured DOFs) - all ``cos^2 >= min_mac`` pairs the group.  Each test
    mode of it is then reported with its MAC against the best combination of the FE group (its projection, ``pairing``
    ``subspace``) and a model mode number from the one-to-one assignment inside the group.

Updating (:func:`update_parameters`)
    Weighted least squares on the logarithms ``x = ln(p / p0)`` of the chosen model parameters::

        min  sum_i ((f_i(x) - f_i,test) / f_i,test)^2 + w_mac^2 sum_i (1 - sqrt(MAC_i))^2 / MAC_i + beta^2 |x|^2

    solved with a bounded trust-region Gauss-Newton method; the Jacobian comes from rebuilding the model with a
    small change of each parameter.  The FE mode that belongs to a target is followed by its MAC, not by its
    number, so modes may cross.  The scaled sensitivities ``d ln f / d ln p`` are returned with a check on whether
    the targets can tell the parameters apart (stiffness and mass of a uniform wing, for one, cannot be told apart
    by frequencies).

References: R. J. Allemang, "The Modal Assurance Criterion - Twenty Years of Use and Abuse", Sound and Vibration,
2003; M. I. Friswell, J. E. Mottershead, "Finite Element Model Updating in Structural Dynamics", Kluwer, 1995.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .errors import InputError

__all__ = ["TestModes", "Correlation", "UpdateResult", "sensor_shapes", "mac_matrix", "pair_modes", "comac",
           "correlate", "update_parameters", "DECK_FACTORS", "parse_factor_name", "apply_deck_factors"]


@dataclass
class TestModes:
    """Measured modes: ``points`` (Np,3) in the axes of the FE model, ``shapes`` (Np,3,nt) in the sensor axes,
    ``Q`` the rotation sensor axes -> model axes, ``measured`` (Np,3) which directions were measured."""
    __test__ = False                                   # not a pytest class
    points: np.ndarray
    shapes: np.ndarray
    freq_hz: np.ndarray
    ids: np.ndarray | None = None
    Q: np.ndarray = field(default_factory=lambda: np.eye(3))
    measured: np.ndarray | None = None
    name: str = "test"
    rotations: np.ndarray | None = None                # (Np,3,nt) measured rotations in the sensor axes, or None
    measured_rot: np.ndarray | None = None             # (Np,3) which rotations were measured

    def __post_init__(self):
        self.points = np.asarray(self.points, float).reshape(-1, 3)
        self.shapes = np.asarray(self.shapes, float)
        self.freq_hz = np.asarray(self.freq_hz, float).ravel()
        if self.shapes.shape != (self.points.shape[0], 3, self.freq_hz.size):
            raise ValueError(f"test shapes {self.shapes.shape} do not fit {self.points.shape[0]} points and "
                             f"{self.freq_hz.size} modes")
        if self.ids is None:
            self.ids = np.arange(1, self.points.shape[0] + 1)
        if self.measured is None:
            a = np.abs(self.shapes).max(axis=2)
            self.measured = a > 1e-9 * max(float(a.max(initial=0.0)), 1e-300)
        if self.rotations is not None:
            self.rotations = np.asarray(self.rotations, float).reshape(self.shapes.shape)
            if self.measured_rot is None:
                a = np.abs(self.rotations).max(axis=2)
                self.measured_rot = a > 1e-9 * max(float(a.max(initial=0.0)), 1e-300)
            if not np.asarray(self.measured_rot).any():
                self.rotations = self.measured_rot = None      # a file without rotations: translations only

    @property
    def has_rotations(self) -> bool:
        return self.rotations is not None

    @property
    def nmodes(self) -> int:
        return self.freq_hz.size


def sensor_shapes(nodes, shapes, points, Q=None):
    """FE motion at the test points: (shapes (Np,3,nm) in the sensor axes, node row (Np,), distance (Np,))."""
    from scipy.spatial import cKDTree
    nodes, shapes, points = np.asarray(nodes, float), np.asarray(shapes, float), np.asarray(points, float)
    dist, idx = cKDTree(nodes).query(points)
    d = points - nodes[idx]
    u = shapes[idx, :3, :] + np.cross(np.moveaxis(shapes[idx, 3:6, :], 1, 2), d[:, None, :]).transpose(0, 2, 1)
    if Q is not None:
        u = np.einsum("ji,pjm->pim", np.asarray(Q, float), u)          # Q^T u
    return u, idx, dist


def mac_matrix(a, b, measured=None) -> np.ndarray:
    """MAC (na, nb) of two real shape sets (Np,3,n) over the measured directions; a zero shape gives 0."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.ones(a.shape[:2], bool) if measured is None else np.asarray(measured, bool)
    A, B = a[m], b[m]
    den = np.outer((A * A).sum(axis=0), (B * B).sum(axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, (A.T @ B) ** 2 / np.where(den > 0, den, 1.0), 0.0)


def pair_modes(mac, min_mac: float = 0.5) -> list[tuple[int, int]]:
    """One-to-one pairs (row, column) with the largest sum of MAC; pairs below ``min_mac`` are left out."""
    from scipy.optimize import linear_sum_assignment
    mac = np.asarray(mac, float)
    if mac.size == 0:
        return []
    r, c = linear_sum_assignment(np.where(mac >= min_mac, mac, 0.0), maximize=True)
    return sorted((int(i), int(j)) for i, j in zip(r, c) if mac[i, j] >= min_mac)


def comac(a, b, pairs, measured) -> np.ndarray:
    """MAC per point over the paired modes (coordinate MAC, all measured directions of the point together);
    nan where nothing was measured.  Every pair is first scaled to the same size."""
    if not pairs:
        return np.full(a.shape[0], np.nan)
    m = np.asarray(measured, bool)[:, :, None]
    A = np.where(m, a[:, :, [i for i, _ in pairs]], 0.0)
    B = np.where(m, b[:, :, [j for _, j in pairs]], 0.0)
    A = A / np.sqrt((A * A).sum(axis=(0, 1)))
    B = B / np.sqrt((B * B).sum(axis=(0, 1)))
    B = B * np.where((A * B).sum(axis=(0, 1)) < 0, -1.0, 1.0)
    num = (A * B).sum(axis=(1, 2)) ** 2
    den = (A * A).sum(axis=(1, 2)) * (B * B).sum(axis=(1, 2))
    small = den <= 1e-24 * max(float(den.max(initial=0.0)), 1e-300)      # clamped point: no motion to compare
    return np.where(small, np.nan, num / np.where(small, 1.0, den))


@dataclass
class Correlation:
    mac: np.ndarray                                    # (nt, na) test x FE
    auto_mac: np.ndarray                               # (nt, nt) test x test
    pairs: list                                        # [(test, FE), ...] 0-based
    freq_test: np.ndarray
    freq_fe: np.ndarray
    comac: np.ndarray
    node: np.ndarray                                   # FE node row of every test point
    distance: np.ndarray
    shapes_fe: np.ndarray                              # (Np,3,na) FE motion at the test points, sensor axes
    rotations: bool = False                            # the MAC includes measured rotations (times rot_length)
    rot_length: float = 1.0
    subspaces: list = field(default_factory=list)      # [dict(test=[i..], model=[j..], cos2=[..])] degenerate groups
    pair_mac: dict = field(default_factory=dict)       # test i -> MAC against the best FE-group combination
    pair_kind: dict = field(default_factory=dict)      # test i -> "subspace j1+j2" (1-based model modes)

    @property
    def error(self) -> np.ndarray:
        """Relative frequency error (FE - test) / test of the pairs."""
        return np.array([self.freq_fe[j] / self.freq_test[i] - 1.0 for i, j in self.pairs])

    def mac_of_pair(self, i: int, j: int) -> float:
        """MAC of pair (test i, model j): the subspace (projection) MAC for a degenerate group, else MAC_ij."""
        return float(self.pair_mac.get(i, self.mac[i, j]))


def _vectors(t, r, m, mr, L):
    """(ndof, n) vectors of the measured translations ``t`` (Np,3,n) and, if given, rotations ``r`` times ``L``."""
    v = [np.asarray(t, float)[np.asarray(m, bool)]]
    if r is not None:
        v.append(L * np.asarray(r, float)[np.asarray(mr, bool)])
    return np.concatenate(v, axis=0)


def _mac(A, B) -> np.ndarray:
    den = np.outer((A * A).sum(axis=0), (B * B).sum(axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, (A.T @ B) ** 2 / np.where(den > 0, den, 1.0), 0.0)


def _clusters(f, tol: float) -> list:
    """Groups (>= 2 members) of indices whose frequencies lie within ``tol`` (relative) of their neighbour."""
    f = np.asarray(f, float)
    o = [int(k) for k in np.argsort(f) if f[k] > 0]
    out, cur = [], o[:1]
    for a, b in zip(o, o[1:]):
        if f[b] - f[a] <= tol * max(f[a], 1e-300):
            cur.append(b)
        else:
            out.append(cur)
            cur = [b]
    if cur:
        out.append(cur)
    return [sorted(c) for c in out if len(c) > 1]


def _orth(A):
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    return U[:, s > 1e-10 * max(float(s.max(initial=0.0)), 1e-300)]


def principal_cos2(A, B) -> np.ndarray:
    """``cos^2`` of the principal angles between the column spaces of ``A`` and ``B`` (descending)."""
    Qa, Qb = _orth(A), _orth(B)
    if Qa.shape[1] == 0 or Qb.shape[1] == 0:
        return np.zeros(min(A.shape[1], B.shape[1]))
    s = np.linalg.svd(Qa.T @ Qb, compute_uv=False)
    out = np.zeros(min(A.shape[1], B.shape[1]))
    out[:min(out.size, s.size)] = np.clip(s[:out.size], 0.0, 1.0) ** 2
    return out


def _subspace_pairs(A, B, ft, ff, M, pairs, min_mac, tol):
    """Degenerate test groups against FE groups (see the module text): new pairs, subspace records, projection
    MACs, labels and the FE combination coefficients ``{test i: (FE indices, c)}``."""
    groups, pmac, kind, comb = [], {}, {}, {}
    pairs = list(pairs)
    fe_groups = _clusters(ff, tol)
    for T in _clusters(ft, tol):
        best = None
        for F in fe_groups:
            if len(F) < len(T):
                continue
            c2 = principal_cos2(A[:, T], B[:, F])
            if best is None or c2.min() > best[1].min():
                best = (F, c2)
        if best is None or best[1].min() < min_mac:
            continue
        F, c2 = best
        groups.append({"test": list(T), "model": list(F), "cos2": c2.tolist()})
        own = [(i, j) for i, j in pairs if i in T]                        # one-to-one pairs of the group are redone
        taken = {j for i, j in pairs if i not in T}
        free = [j for j in F if j not in taken]
        if len(free) < len(T):
            continue
        from scipy.optimize import linear_sum_assignment
        r, c = linear_sum_assignment(M[np.ix_(T, free)], maximize=True)
        pairs = [p for p in pairs if p not in own] + [(T[a], free[b]) for a, b in zip(r, c)]
        BF = B[:, F]
        for i in T:
            coef = np.linalg.lstsq(BF, A[:, i], rcond=None)[0]
            proj = BF @ coef
            na = float(A[:, i] @ A[:, i])
            pmac[i] = float((A[:, i] @ proj) ** 2 / max(na * float(proj @ proj), 1e-300))
            kind[i] = "subspace " + "+".join(str(j + 1) for j in F)
            comb[i] = (list(F), coef)
    return sorted(pairs), groups, pmac, kind, comb


def correlate(test: TestModes, nodes, shapes, freq_hz, min_mac: float = 0.5,
              max_distance: float | None = None, dofs: str = "measured", degenerate_tol: float = 1e-4) -> Correlation:
    """Compare the test modes with FE modes (``nodes`` (Nn,3), ``shapes`` (Nn,6,na), ``freq_hz``).  ``dofs``:
    ``measured`` (rotations too when the test file and the FE modes have them) or ``translations``;
    ``degenerate_tol``: relative frequency spread of a degenerate group (0: no subspace pairing)."""
    if dofs not in ("measured", "translations"):
        raise ValueError(f"dofs = {dofs!r}: 'measured' or 'translations'")
    if not test.measured.any() and not test.has_rotations:
        raise InputError("The test file holds no motion: every mode shape is zero.", field_name="test_modes_file")
    u, idx, dist = sensor_shapes(nodes, shapes, test.points, test.Q)
    sh = np.asarray(shapes, float)
    rot = dofs == "measured" and test.has_rotations and sh.shape[1] >= 6 and bool(np.abs(sh[:, 3:6]).max() > 0)
    used = test.measured.any(axis=1) | (test.measured_rot.any(axis=1) if rot else False)
    if max_distance is not None and dist[used].max() > max_distance:
        far = int(np.argmax(np.where(used, dist, -1.0)))
        raise InputError(
            f"{int((dist[used] > max_distance).sum())} of {int(used.sum())} test points are farther than {max_distance:g} m from "
            f"any node of the model (point {test.ids[far]}: {dist[far]:.4g} m). The test geometry does not lie on the "
            "model.", field_name="test_max_distance",
            hint="Check test_length_scale, test_rotate and test_translate, or raise test_max_distance.")
    ff = np.asarray(freq_hz, float)
    if not rot and not degenerate_tol:                                  # the translation-only MAC as before
        M = mac_matrix(test.shapes, u, test.measured)
        pairs = pair_modes(M, min_mac)
        return Correlation(M, mac_matrix(test.shapes, test.shapes, test.measured), pairs, test.freq_hz,
                           ff, comac(test.shapes, u, pairs, test.measured), idx, dist, u)
    L = 1.0
    if rot:
        p = test.points[used]
        L = float(np.sqrt(np.mean(np.sum((p - p.mean(axis=0)) ** 2, axis=1)))) or 1.0
        th = sh[idx, 3:6, :]
        if test.Q is not None:
            th = np.einsum("ji,pjm->pim", np.asarray(test.Q, float), th)
        rt, rf, mr = test.rotations, th, test.measured_rot
    else:
        rt = rf = mr = None
    A = _vectors(test.shapes, rt, test.measured, mr, L)
    B = _vectors(u, rf, test.measured, mr, L)
    M = _mac(A, B)
    pairs = pair_modes(M, min_mac)
    groups, pmac, kind, comb = [], {}, {}, {}
    if degenerate_tol and degenerate_tol > 0:
        pairs, groups, pmac, kind, comb = _subspace_pairs(A, B, test.freq_hz, ff, M, pairs, min_mac, degenerate_tol)
    # coordinate MAC on translations (+ L x rotations) of each point; a subspace pair uses its FE combination
    ta = np.concatenate([test.shapes, L * rt], axis=1) if rot else test.shapes
    fa = np.concatenate([u, L * rf], axis=1) if rot else u
    ma = np.concatenate([test.measured, mr], axis=1) if rot else test.measured
    fb = fa.copy()
    for i, (F, coef) in comb.items():
        j = dict(pairs).get(i)
        if j is not None:
            fb[:, :, j] = fa[:, :, F] @ coef
    cm = comac(ta, fb, pairs, ma)
    return Correlation(M, _mac(A, A), pairs, test.freq_hz, ff, cm, idx, dist, u, rotations=rot, rot_length=L,
                       subspaces=groups, pair_mac=pmac, pair_kind=kind)


# ----------------------------------------------------------------------------------------------- updating
@dataclass
class UpdateResult:
    names: list
    p0: np.ndarray
    p: np.ndarray
    targets: np.ndarray                                # target frequencies [Hz]
    freq0: np.ndarray                                  # FE frequencies of the targets before / after
    freq: np.ndarray
    mode0: np.ndarray                                  # 0-based FE mode of every target before / after
    mode: np.ndarray
    mac0: np.ndarray
    mac: np.ndarray
    sensitivity: np.ndarray                            # (targets, parameters) d ln f / d ln p at the solution
    n_builds: int
    converged: bool
    message: str
    at_limit: list                                     # names of parameters on their bound
    weak: list                                         # names with practically no influence on the targets
    inseparable: list                                  # names of parameters the targets cannot tell apart

    @property
    def factor(self):
        return self.p / self.p0


def update_parameters(build, names, p0, targets, shape_mac, *, pairs=None, mac_weight: float = 0.0,
                      regularization: float = 0.01, max_change: float = 0.5, max_iter: int = 20,
                      min_mac: float = 0.3, step: float = 1e-3, log=None, progress=None) -> UpdateResult:
    """Fit ``names`` (start values ``p0`` > 0) to the ``targets`` [Hz].

    ``build(p) -> model`` rebuilds the structure and ``shape_mac(model) -> (freq_hz (na,), MAC (nt, na))`` compares
    it with the targets.  ``pairs`` = [(target, FE mode)] names the targets that take part (default: the pairs of the
    start model above ``min_mac``).  ``max_change`` limits every parameter to ``p0 / (1 + c) ... p0 (1 + c)``."""
    from scipy.optimize import least_squares
    say = log or (lambda s: None)
    p0 = np.asarray(p0, float)
    targets = np.asarray(targets, float)
    if np.any(~(p0 > 0)):
        bad = names[int(np.argmax(~(p0 > 0)))]
        raise InputError(f"{bad} has no positive start value, so it cannot be scaled.", field_name="update_parameters")
    cache: dict = {}
    count = {"n": 0}

    def state(x):
        key = tuple(np.round(x, 14))
        if key not in cache:
            count["n"] += 1
            f, M = shape_mac(build(p0 * np.exp(x)))
            cache[key] = (np.asarray(f, float), np.asarray(M, float))
            if progress:
                progress(count["n"])
        return cache[key]

    f0, M0 = state(np.zeros(p0.size))
    if pairs is None:
        pairs = pair_modes(M0, min_mac)
    if not pairs:
        raise InputError("No test mode resembles a mode of the model, so there is nothing to fit.",
                         field_name="test_modes_file",
                         hint="Run mode correlation first and check the geometry of the test points.")
    rows = np.array([i for i, _ in pairs], int)
    ft = targets[rows]

    def follow(x):
        f, M = state(x)
        got = dict(pair_modes(M[rows], 0.0))               # every target keeps one mode, however low the MAC
        j = np.array([got[i] for i in range(rows.size)], int)
        return f[j], j, M[rows, j]

    def residual(x):
        f, _, m = follow(x)
        r = [(f - ft) / ft]
        if mac_weight > 0:
            m = np.maximum(m, 1e-3)
            r.append(mac_weight * (1.0 - np.sqrt(m)) / np.sqrt(m))
        if regularization > 0:
            r.append(regularization * x)
        return np.concatenate(r)

    def jac(x):
        r0 = residual(x)
        J = np.zeros((r0.size, x.size))
        for k in range(x.size):
            h = step if x[k] + step < lim else -step
            y = x.copy()
            y[k] += h
            J[:, k] = (residual(y) - r0) / h
        return J

    lim = float(np.log1p(max_change))
    fa0, j0, m0 = follow(np.zeros(p0.size))
    say(f"  start: rms frequency error {100 * np.sqrt(np.mean((fa0 / ft - 1) ** 2)):.3g} %")
    sol = least_squares(residual, np.zeros(p0.size), jac=jac, bounds=(-lim, lim), method="trf", x_scale=1.0,
                        xtol=1e-5, ftol=1e-7, gtol=1e-9, max_nfev=max_iter)
    x = sol.x
    fa, j1, m1 = follow(x)
    say(f"  end:   rms frequency error {100 * np.sqrt(np.mean((fa / ft - 1) ** 2)):.3g} % after {count['n']} model "
        "builds")
    J = jac(x)[:rows.size] * (ft / fa)[:, None]            # d ln f / d ln p
    size = np.sqrt((J * J).sum(axis=0))
    weak = [names[k] for k in range(x.size) if size[k] < 1e-3]
    strong = [k for k in range(x.size) if size[k] >= 1e-3]
    insep: list = []
    if len(strong) > 1:
        U, s, Vt = np.linalg.svd(J[:, strong] / size[strong], full_matrices=True)
        s = np.concatenate([s, np.zeros(len(strong) - s.size)])
        mix = [k for q in np.where(s < 0.02 * s[0])[0] for k in np.where(np.abs(Vt[q]) > 0.2)[0]]
        insep = [names[strong[k]] for k in sorted(set(mix))]
    at = [names[k] for k in range(x.size) if abs(abs(x[k]) - lim) < 1e-3 * lim]
    return UpdateResult(list(names), p0, p0 * np.exp(x), ft, fa0, fa, j0, j1, m0, m1, J, count["n"],
                        bool(sol.status > 0), str(sol.message), at, weak, insep)


# ------------------------------------------------------------------------- factors on Nastran deck properties
DECK_FACTORS = {
    "E": "stiffness of a material (MID): all moduli of a MAT1 / MAT2 / MAT8",
    "RHO": "density of a material (MID)",
    "T": "thickness of a shell or shear-panel property (PID); all plies of a PCOMP",
    "A": "cross-section area of a bar, beam or rod property (PID)",
    "I": "bending inertias I1, I2, I12 of a bar or beam property (PID)",
    "J": "torsion constant of a bar, beam or rod property (PID)",
    "K": "stiffness of a spring or bushing property (PELAS / PBUSH id) or of a CELAS2 element (EID)",
    "M": "mass and inertia of a CONM2 (EID)",
}


def parse_factor_name(name) -> tuple[str, int] | None:
    """``"E:3"`` -> ("E", 3); None when the text is not a deck factor."""
    a, sep, b = str(name).strip().partition(":")
    if not sep or a.strip().upper() not in DECK_FACTORS or not b.strip().isdigit():
        return None
    return a.strip().upper(), int(b)


def apply_deck_factors(deck, factors: dict) -> None:
    """Multiply properties of a :class:`~flaap.io.nastran_fe.NastranDeck` in place; ``factors`` = {"E:3": 1.05}."""
    for name, fac in factors.items():
        parsed = parse_factor_name(name)
        if parsed is None:
            raise InputError(f"{name!r} is not a property of a Nastran deck.", field_name="fe_factors",
                             hint="fe_factors E:1, 1.05, T:3, 0.97   # kinds: " + ", ".join(DECK_FACTORS))
        fac = float(fac)
        if not (np.isfinite(fac) and fac > 0):
            raise InputError(f"The factor of {name} must be a number above 0 (got {fac:g}).", field_name="fe_factors",
                             hint=f"fe_factors {name}, 1.05")
        have = _FACTOR[parsed[0]](deck, parsed[1], fac)
        if have is not None:
            ids = ", ".join(str(i) for i in sorted(have)[:12]) + (" ..." if len(have) > 12 else "")
            raise InputError(f"{name}: the deck has no such item ({DECK_FACTORS[parsed[0]]}).", field_name="fe_factors",
                             hint=f"numbers in the deck for {parsed[0]}: {ids or 'none'}")


def _scale(d: dict, keys, fac):
    for k in keys:
        if d.get(k) is not None:
            d[k] = d[k] * fac


def _f_e(deck, i, fac):
    if i not in deck.mats:
        return deck.mats
    _scale(deck.mats[i], ("G", "Gs", "E", "Gm"), fac)


def _f_rho(deck, i, fac):
    if i not in deck.mats:
        return deck.mats
    _scale(deck.mats[i], ("rho",), fac)


def _f_t(deck, i, fac):
    if i in deck.pshell:
        _scale(deck.pshell[i], ("t",), fac)
    elif i in deck.pcomp:
        p = deck.pcomp[i]
        p["plies"] = [(m, t * fac, th) for m, t, th in p["plies"]]
        _scale(p, ("z0",), fac)
    elif i in deck.pshear:
        _scale(deck.pshear[i], ("t",), fac)
        return None
    else:
        return {**deck.pshell, **deck.pcomp, **deck.pshear}
    for kind, els in deck.shells.items():                  # corner thicknesses on the element card (not relative)
        deck.shells[kind] = [e[:7] + (tuple(None if x is None else x * fac for x in e[7]),)
                             if e[1] == i and e[7] is not None and not e[6] else e for e in els]


def _bar_factor(keys, rod_key):
    def f(deck, i, fac):
        if i in deck.pbar:
            p = deck.pbar[i]
            _scale(p, keys, fac)
            if p.get("prop_at") is not None:
                at = p["prop_at"]
                p["prop_at"] = lambda s: {k: x * fac if k in keys else x for k, x in at(s).items()}
            if p.get("stations"):
                p["stations"] = [(s, {k: x * fac if k in keys else x for k, x in q.items()}) for s, q in p["stations"]]
        elif rod_key and i in deck.prod and rod_key in deck.prod[i]:
            _scale(deck.prod[i], (rod_key,), fac)
        else:
            return {**deck.pbar, **(deck.prod if rod_key else {})}
    return f


def _f_k(deck, i, fac):
    own = {s["eid"]: s for s in deck.springs if "value" in s}
    if i in deck.pelas:
        deck.pelas[i] = deck.pelas[i] * fac
    elif i in deck.pbush:
        deck.pbush[i] = [k * fac for k in deck.pbush[i]]
    elif i in own:
        _scale(own[i], ("value",), fac)
    else:
        return {**deck.pelas, **deck.pbush, **own}


def _f_m(deck, i, fac):
    own = {c["eid"]: c for c in deck.conm2}
    if i not in own:
        return own
    _scale(own[i], ("m", "J"), fac)


_FACTOR = {"E": _f_e, "RHO": _f_rho, "T": _f_t, "A": _bar_factor(("A",), "A"),
           "I": _bar_factor(("I1", "I2", "I12"), None), "J": _bar_factor(("J",), "J"), "K": _f_k, "M": _f_m}
