"""Subsonic Doublet-Lattice Method (Albano & Rodden 1969).

Replaces the Fortran ``DLM.f90`` / ``AIC_calculation`` / ``A_matrix``
routines (only their object files survived).  Formulation:

* steady part ``D0`` from horseshoe vortices (:mod:`flaap.aero.vlm`)
* oscillatory increment ``D1`` from the Landahl (1967) kernel, with the
  Laschka 11-term exponential approximation of the integrals ``I1``,
  ``I2`` and the quartic spanwise approximation of Rodden, Taylor &
  McIntosh (1998, J. Aircraft 35(5))::

      D = D0 + (dx_s / 8 pi) * int_{-e}^{e} [ P1/r1^2 + P2/r1^4 ] d(eta)

      P1 = (K1 exp(-i w x0/U) - K10) T1
      P2 = (K2 exp(-i w x0/U) - K20) T2*

Normalwash convention::

    w_r / U = sum_s D[r, s] * dCp_s ,  dCp = Cp_lower - Cp_upper

with simple-harmonic motion ``exp(+i w t)``.  The spanwise integration is
done in closed form; the weights that map the five kernel samples to the
integral depend only on geometry and are cached, so evaluating ``D(k)``
for many reduced frequencies is cheap.
"""
from __future__ import annotations

from functools import cached_property

import numpy as np

from ..geometry import AeroMesh
from .shared import current, exact_hash
from .vlm import steady_aic


def plane_boxes(mesh) -> np.ndarray:
    """Boxes in the symmetry plane y = 0 of a ``symmetric`` half model (a centreline fin), as indices.  Such a box is
    its own mirror image with the opposite load: it carries nothing, and its row and column of ``D`` vanish."""
    if mesh is None or getattr(mesh, "symmetry", "none") != "symmetric":
        return np.zeros(0, int)
    c = np.asarray(mesh.corners, float)
    size = float(np.ptp(c.reshape(-1, 3), axis=0).max()) or 1.0
    return np.nonzero(np.abs(c[:, :, 1]).max(axis=1) <= 1e-9 * size)[0]


def hold_plane_boxes(D, mesh):
    """``D`` with the equation ``dCp = 0`` in the rows of :func:`plane_boxes` (unchanged without such boxes); their
    normalwash is zero (:func:`still_plane_boxes`)."""
    i = plane_boxes(mesh)
    if i.size:
        D = np.array(D)
        D[i] = 0.0
        D[i, i] = 1.0
    return D


def still_plane_boxes(W, mesh):
    """Normalwash ``W`` (first rows = the boxes of ``mesh``) without the motion of :func:`plane_boxes`."""
    i = plane_boxes(mesh)
    if i.size:
        W = np.array(W)
        W[i] = 0.0
    return W

# Laschka coefficients (Rodden et al. 1998, Table / Desmarais refinement not used)
_LA = np.array([0.24186198, -2.7918027, 24.991079, -111.59196, 271.43549,
                -305.75288, -41.18363, 545.98537, -644.78155, 328.72755,
                -64.279511])
_LC = 0.372
_NC = _LC * np.arange(1, 12)

_SNODE = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
_VINV = np.linalg.inv(np.vander(_SNODE, 5, increasing=True))  # b = VINV @ P
_GL_X, _GL_W = np.polynomial.legendre.leggauss(12)
_LAG_GL = np.vander(_GL_X, 5, increasing=True) @ _VINV          # (12,5) basis at GL pts

# relation between the Landahl-kernel integral and the horseshoe D0
# (verified numerically in tests/test_dlm.py::test_kernel_sign)
KERNEL_SIGN = 1.0

_PLANAR_TOL = 1e-6   # |zbar| / e below which the sending/receiving pair is coplanar
_FAR = 3.0           # receivers farther than _FAR * e use Gauss quadrature weights
_EDGE_TOL = 1e-6     # coplanar receiver within _EDGE_TOL * e of a sending strip's edge line: finite part (_moments)
# Near-field pairs with |zbar| < _NEAR_PLANAR * e use the coplanar (finite-part) weights.  The non-planar
# closed form subtracts two O(1/zbar) integrals (P1/r1^2 and P2 zbar^2/r1^4) that cancel only up to the
# quartic-fit error of the kernel samples: a receiver zbar above a sending strip's wake got a spurious
# error ~ 4e-4 e / zbar of max |D1| (wing + tail 7 chords behind it, k = 0.5: 200 x max |D1| at
# zbar = 2e-6 e, 20 % at 2e-3 e, 2.6 % at 0.02 e), while moving the receiver from zbar = 0 to 0.02 e changes
# D1 by about 0.5 %.  Exactly coplanar pairs and all far-field pairs are unchanged (core_fixes study).
# Superseded: every near-field pair with |zbar| >= _PLANAR_TOL e now uses the cancellation-free weights of
# _moments_nonplanar (_PairBlock.np_idx), which tend continuously to the coplanar ones; the _NEAR_PLANAR
# selection no longer changes the AIC (kept for the constant's users).
_NEAR_PLANAR = 0.02


def _threads() -> int:
    """Worker threads for the AIC kernel (env FLAAP_THREADS, default min(cpu count, 16))."""
    import os
    try:
        n = int(os.environ.get("FLAAP_THREADS", "0"))
    except ValueError:
        n = 0
    return max(1, n if n > 0 else min(os.cpu_count() or 1, 16))


# ----------------------------------------------------------------- kernel
def _laschka(u: np.ndarray, k1: np.ndarray):
    """I1 and 3*I2 for u >= 0 (arrays broadcastable); real arithmetic inside."""
    E = _LA * np.exp(-np.multiply.outer(u, _NC))            # (...,11)
    kk = k1[..., None]
    den = 1.0 / (_NC * _NC + kk * kk)
    ir = _NC * den                                           # Re 1/s_n
    ii = -kk * den                                           # Im 1/s_n
    S1r = np.sum(E * ir, axis=-1)
    S1i = np.sum(E * ii, axis=-1)
    uu = u[..., None]
    NE = _NC * E
    S2r = np.sum(NE * (uu * ir + ir * ir - ii * ii), axis=-1)
    S2i = np.sum(NE * (uu * ii + 2 * ir * ii), axis=-1)
    sq = np.sqrt(1.0 + u * u)
    g = 1.0 - u / sq
    eu = np.exp(-1j * k1 * u)
    I1 = eu * ((g + k1 * S1i) - 1j * (k1 * S1r))
    Tr = 2 * S1r - S2r
    Ti = 2 * S1i - S2i
    I2_3 = eu * ((2 * g - u / sq ** 3 + k1 * Ti) - 1j * (k1 * Tr))
    return I1, I2_3


def landahl_kernel(x0, r1, k1, mach):
    """Landahl's K1, K2 and their steady values K10, K20.

    ``x0`` streamwise distance receiver - sender, ``r1`` lateral distance
    (> 0), ``k1 = w r1 / U``.  Arrays broadcast elementwise.
    """
    x0 = np.asarray(x0, float)
    r1 = np.asarray(r1, float)
    k1 = np.asarray(k1, float) * np.ones_like(r1)
    b2 = 1.0 - mach ** 2
    R = np.sqrt(x0 * x0 + b2 * r1 * r1)
    u1 = (mach * R - x0) / (b2 * r1)
    au = np.abs(u1)
    I1, I23 = _laschka(au, k1)
    neg = u1 < 0
    if np.any(neg):                                   # u1 < 0: reflect about u = 0 (only where needed)
        kn = k1[neg]
        I10, I230 = _laschka(np.zeros_like(kn), kn)
        I1 = I1.copy()
        I23 = I23.copy()
        I1[neg] = 2 * I10.real - I1[neg].real + 1j * I1[neg].imag
        I23[neg] = 2 * I230.real - I23[neg].real + 1j * I23[neg].imag
    sq = np.sqrt(1 + u1 * u1)
    eu = np.exp(-1j * k1 * u1)
    K1 = I1 + mach * r1 * eu / (R * sq)
    K2 = (-I23 - 1j * k1 * mach ** 2 * r1 ** 2 * eu / (R * R * sq)
          - (mach * r1 / R) * ((1 + u1 * u1) * b2 * r1 * r1 / (R * R) + 2
                               + mach * r1 * u1 / R) * eu / sq ** 3)
    K10 = 1.0 + x0 / R
    K20 = -2.0 - (x0 / R) * (2.0 + b2 * r1 * r1 / (R * R))
    return K1, K2, K10, K20


# ------------------------------------------------------------ integration
def _moments(ybar, zbar, e, planar):
    """Spanwise moments for the quartic integration (near field).

    Returns weights W1 (…,5) for int P1/r1^2 and W2 (…,5) for int P2/r1^4.

    Receiver on an edge line of a coplanar sending strip (|ybar| = e within _EDGE_TOL e, e.g. a tail whose
    strip edges continue the wing's): the trailing edge vortex of the strip passes through the point and the
    integrals diverge (J0 = 1/ta - 1/tb has a pole of opposite sign on either side, J1 = ln|tb/ta| a log
    singularity).  Their Hadamard finite part is used, the singular term of that edge dropped: J0 is the
    mean of the two one-sided limits, the log is measured against the strip width 2e (ln(2e/2e) = 0).  This
    matches the steady part (vlm._segment: a vortex line through the point induces nothing there) and keeps
    the AIC finite; the result still depends on the alignment, so mesh_check.edge_line_hits warns about it
    (CFG-MESH-004).  Strips of one surface never meet this case (receivers lie on strip centre lines).
    """
    ta = -e - ybar
    tb = e - ybar
    z = np.abs(zbar)
    zs = np.where(planar, 1.0, z)
    z2 = np.where(planar, 0.0, z * z)
    on_a = planar & (np.abs(ta) < _EDGE_TOL * e)         # receiver on the strip's left / right edge line
    on_b = planar & (np.abs(tb) < _EDGE_TOL * e) & ~on_a
    tas = np.where(on_a, 1.0, ta)
    tbs = np.where(on_b, 1.0, tb)
    with np.errstate(divide="ignore", invalid="ignore"):
        J0 = np.where(planar, np.where(on_a, 0.0, 1.0 / tas) - np.where(on_b, 0.0, 1.0 / tbs),
                      (np.arctan(tb / zs) - np.arctan(ta / zs)) / zs)
        J1 = np.where(planar, np.log(np.where(on_b, 2 * e, np.abs(tbs)))
                      - np.log(np.where(on_a, 2 * e, np.abs(tas))),
                      0.5 * np.log((tb * tb + z2) / (ta * ta + z2)))
    J2 = (tb - ta) - z2 * J0
    J3 = 0.5 * (tb ** 2 - ta ** 2) - z2 * J1
    J4 = (tb ** 3 - ta ** 3) / 3.0 - z2 * J2
    J = [J0, J1, J2, J3, J4]
    # second family (only non-planar)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = lambda t: t / (t * t + z2)                       # noqa: E731
        L0 = np.where(planar, 0.0, (F(tb) - F(ta) + J0) / (2 * np.where(planar, 1.0, z2)))
        L1 = np.where(planar, 0.0, -0.5 * (1.0 / (tb * tb + z2) - 1.0 / (ta * ta + z2)))
    L2 = J0 - z2 * L0
    L3 = J1 - z2 * L1
    L4 = J2 - z2 * L2
    L = [L0, L1, L2, L3, L4]
    # moments in eta: int eta^m f = sum_k C(m,k) ybar^(m-k) J_k
    from math import comb
    W1 = np.zeros(ybar.shape + (5,))
    W2 = np.zeros(ybar.shape + (5,))
    for m in range(5):
        Im = sum(comb(m, kk) * ybar ** (m - kk) * J[kk] for kk in range(m + 1))
        Lm = sum(comb(m, kk) * ybar ** (m - kk) * L[kk] for kk in range(m + 1))
        sc = e ** m
        W1 += (Im / sc)[..., None] * _VINV[m][None, :]
        W2 += (Lm / sc)[..., None] * _VINV[m][None, :]
    W2 = np.where(planar[..., None], 0.0, W2)
    return W1, W2


def _gauss_weights(ybar, zbar, e):
    """Far-field weights by 12-point Gauss quadrature of the Lagrange basis."""
    eta = e[..., None] * _GL_X                              # (…,12)
    r2 = (ybar[..., None] - eta) ** 2 + zbar[..., None] ** 2
    w1 = (e[..., None] * _GL_W) / r2                        # (…,12)
    w2 = w1 / r2
    return w1 @ _LAG_GL, w2 @ _LAG_GL


def _moments_nonplanar(ybar, zbar, e, cdg, sdg):
    """Near-field weights of a non-coplanar pair (``zbar != 0``) in the cancellation-free form.

    The two parts of the increment, ``int N1 T1 / r1^2`` and ``int N2 T2 / r1^4`` with ``N1 = K1 e^{-i w x0/U}
    - K10``, ``N2 = K2 e^{..} - K20``, ``T1 = cos dg``, ``T2 = zbar (zbar cos dg - y0 sin dg)``, ``y0 = ybar - eta``,
    are each O(1/zbar) when the receiver lies over the sending strip; their sum is finite because ``N2 + 2 N1
    = O(r1^2)`` as ``r1 -> 0`` (checked numerically for the Laschka kernel; for the steady part ``K20 + 2 K10 =
    -(x0/R) beta^2 r1^2 / R^2`` exactly, R^2 = x0^2 + beta^2 r1^2).  Fitting N1 and N2 separately by quartics
    (Rodden, Taylor & McIntosh 1998) leaves the quartic-fit error of ``N2 + 2 N1`` multiplied by 1/zbar:
    relative errors 0.3 / 3 / 3e3 at zbar/e = 1e-2 / 1e-3 / 1e-6 (audit s3c).  Rewriting the integrand exactly as

        N1 T1/r1^2 + N2 T2/r1^4 = N1 G + Dt H,   Dt = (N2 + 2 N1) / r1^2,
        G = T1/r1^2 - 2 T2/r1^4 = [cos dg (t^2 - z^2) - 2 z t sin dg] / (t^2 + z^2)^2,
        H = T2/r1^2 = z (z cos dg + t sin dg) / (t^2 + z^2),       t = eta - ybar,  z = zbar,

    and fitting N1 and the regular Dt by the same quartic removes the cancellation: G integrates to finite
    values for every z (its z -> 0 limit is the coplanar finite part cos dg / t^2, so the coplanar branch is
    approached continuously) and H is bounded.  Moments, with J_k = int t^k/(t^2+z^2), L_k = int t^k/(t^2+z^2)^2,
    P_k = int t^k, F(t) = t/(t^2+z^2) over t in [-e-ybar, e-ybar]:

        int G0 t^k:  G_0 = -[F],  G_1 = J_1 + z^2 [1/(t^2+z^2)],  G_{k+2} = P_k - 3 z^2 J_k + 2 z^4 L_k
        (G0 = (t^2 - z^2)/(t^2 + z^2)^2), plus -2 z sin dg L_{k+1};   int H t^k = z (z cos dg J_k + sin dg J_{k+1}).

    Returns ``(WG, WH)`` (..., 5): weights of the five kernel samples for ``int N1 G`` and ``int Dt H``.
    """
    from math import comb
    ta = -e - ybar
    tb = e - ybar
    z = zbar
    z2 = z * z
    az = np.abs(z)
    F = lambda t: t / (t * t + z2)                           # noqa: E731
    Q = lambda t: 1.0 / (t * t + z2)                         # noqa: E731
    J0 = (np.arctan(tb / az) - np.arctan(ta / az)) / az
    J1 = 0.5 * np.log((tb * tb + z2) / (ta * ta + z2))
    P = [(tb ** (k + 1) - ta ** (k + 1)) / (k + 1) for k in range(6)]
    J = [J0, J1]
    for k in range(4):
        J.append(P[k] - z2 * J[k])                           # J_{k+2}
    z2L0 = 0.5 * (F(tb) - F(ta) + J0)                        # z^2 L_0 (no division by z^2)
    L1 = -0.5 * (Q(tb) - Q(ta))
    L = [None, L1, J0 - z2L0]                                 # L_2 = J_0 - z^2 L_0
    for k in range(1, 4):
        L.append(J[k] - z2 * L[k])                           # L_{k+2}, k = 1..3 -> L_3..L_5
    z4L = [z2 * z2L0, z2 * z2 * L1, z2 * z2 * L[2]]          # z^4 L_k, k = 0..2
    G = [-(F(tb) - F(ta)), J1 + z2 * (Q(tb) - Q(ta))]
    for k in range(3):
        G.append(P[k] - 3 * z2 * J[k] + 2 * z4L[k])
    Gt = [cdg * G[k] - 2 * z * sdg * L[k + 1] for k in range(5)]
    Ht = [z * (z * cdg * J[k] + sdg * J[k + 1]) for k in range(5)]
    WG = np.zeros(ybar.shape + (5,))
    WH = np.zeros(ybar.shape + (5,))
    for m in range(5):
        gm = sum(comb(m, kk) * ybar ** (m - kk) * Gt[kk] for kk in range(m + 1))
        hm = sum(comb(m, kk) * ybar ** (m - kk) * Ht[kk] for kk in range(m + 1))
        sc = e ** m
        WG += (gm / sc)[..., None] * _VINV[m][None, :]
        WH += (hm / sc)[..., None] * _VINV[m][None, :]
    return WG, WH


class _PairBlock:
    """Geometry of all receiver/sender pairs for one set of sending boxes."""

    def __init__(self, rec, nrm_gamma, snd: AeroMesh, factor: float):
        self.factor = factor
        mid = 0.5 * (snd.A + snd.B)
        d = rec[:, None, :] - mid[None, :, :]
        cg, sg = np.cos(snd.gamma)[None, :], np.sin(snd.gamma)[None, :]
        ybar = d[..., 1] * cg + d[..., 2] * sg
        zbar = -d[..., 1] * sg + d[..., 2] * cg
        e = np.broadcast_to(snd.e[None, :], ybar.shape)
        eta = e[..., None] * _SNODE                          # (Nr,Ns,5)
        self.x0 = d[..., 0][..., None] - eta * snd.tan_sweep[None, :, None]
        y0 = ybar[..., None] - eta
        self.r1 = np.sqrt(y0 * y0 + zbar[..., None] ** 2)
        dg = nrm_gamma[:, None] - snd.gamma[None, :]
        self.T1 = np.cos(dg)
        self.T2 = zbar[..., None] * (zbar[..., None] * np.cos(dg)[..., None]
                                     - y0 * np.sin(dg)[..., None])
        far = np.hypot(ybar, zbar) > _FAR * e
        # near field: |zbar| < _NEAR_PLANAR e uses the coplanar weights (see _NEAR_PLANAR)
        planar = np.abs(zbar) < np.where(far, _PLANAR_TOL, _NEAR_PLANAR) * e
        W1 = np.empty(ybar.shape + (5,))
        W2 = np.empty(ybar.shape + (5,))
        if np.any(far):
            W1[far], W2[far] = _gauss_weights(ybar[far], zbar[far], e[far])
        nf = ~far
        if np.any(nf):
            W1[nf], W2[nf] = _moments(ybar[nf], zbar[nf], e[nf], planar[nf])
        W2[planar] = 0.0
        self.planar = planar
        self.W1 = W1
        self.W2 = W2
        self.dx = snd.chord[None, :]
        # near-field non-coplanar pairs (0 < |zbar|, including those inside _NEAR_PLANAR): cancellation-free
        # form of _moments_nonplanar; increment() overwrites their entries with sum A1 N1 + A2 N2.
        npn = ~far & (np.abs(zbar) >= _PLANAR_TOL * e)
        self.np_idx = None
        if np.any(npn):
            r, c = np.nonzero(npn)
            WG, WH = _moments_nonplanar(ybar[r, c], zbar[r, c], e[r, c], np.cos(dg[r, c]), np.sin(dg[r, c]))
            WHr = WH / (self.r1[r, c] ** 2)
            self.np_idx = (r, c)
            self.A1n = WG + 2.0 * WHr                         # weights of N1 = K1 e^{..} - K10
            self.A2n = WHr                                    # weights of N2 = K2 e^{..} - K20

    def increment(self, w_over_u: float, mach: float) -> np.ndarray:
        if w_over_u == 0.0:
            return np.zeros(self.x0.shape[:2], complex)
        out = np.empty(self.x0.shape[:2], complex)
        nr = self.x0.shape[0]
        nt = _threads()
        per_row = max(1, self.x0.shape[1] * self.x0.shape[2] if self.x0.ndim > 2 else self.x0.shape[1])
        chunk = max(1, int((4e5 if nt == 1 else 3e4) // per_row))    # small chunks stay in cache
        if nt > 1:
            chunk = max(1, min(chunk, -(-nr // (2 * nt))))

        def run(i0):
            sl = slice(i0, min(nr, i0 + chunk))
            x0 = self.x0[sl]
            r1 = self.r1[sl]
            zero = r1 < 1e-12 * (np.abs(x0) + 1.0)
            r1s = np.where(zero, 1.0, r1)
            K1, K2, K10, K20 = landahl_kernel(x0, r1s, w_over_u * r1s, mach)
            ph = np.exp(-1j * w_over_u * x0)
            P1 = (K1 * ph - K10) * self.T1[sl][..., None]
            P1 = np.where(zero, np.where(x0 > 0, 2 * ph - 2, 0.0) * self.T1[sl][..., None], P1)
            P2 = (K2 * ph - K20) * self.T2[sl]
            P2 = np.where(zero, 0.0, P2)
            s = np.sum(self.W1[sl] * P1, axis=-1) + np.sum(self.W2[sl] * P2, axis=-1)
            out[sl] = s * self.dx / (8 * np.pi)

        starts = range(0, nr, chunk)
        if nt > 1 and len(starts) > 1:                 # numpy releases the GIL: row chunks run in parallel
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=min(nt, len(starts))) as ex:
                list(ex.map(run, starts))
        else:
            for i0 in starts:
                run(i0)
        if self.np_idx is not None:                     # non-coplanar near-field pairs (_moments_nonplanar)
            r, c = self.np_idx
            x0, r1 = self.x0[r, c], self.r1[r, c]           # r1 >= |zbar| > 0
            K1, K2, K10, K20 = landahl_kernel(x0, r1, w_over_u * r1, mach)
            ph = np.exp(-1j * w_over_u * x0)
            s = np.sum(self.A1n * (K1 * ph - K10) + self.A2n * (K2 * ph - K20), axis=-1)
            out[r, c] = s * self.dx[0, c] / (8 * np.pi)
        return KERNEL_SIGN * self.factor * out


class DLM:
    """Doublet-lattice AIC generator for one mesh and Mach number.

    >>> dlm = DLM(mesh, mach=0.5)
    >>> D = dlm.aic(k=0.3, bref=0.5)    # complex (N, N)
    """

    def __init__(self, mesh: AeroMesh, mach: float,
                 receivers: np.ndarray | None = None,
                 receiver_gamma: np.ndarray | None = None):
        if not 0.0 <= mach < 1.0:
            raise ValueError("DLM requires 0 <= M < 1")
        self.mesh = mesh
        self.mach = mach
        self._rec = mesh.colloc if receivers is None else receivers
        self._gam = mesh.gamma if receiver_gamma is None else receiver_gamma
        self._cache: dict[float, np.ndarray] = {}
        self._store, self._group = current(), None      # matrices kept between the runs of a study
        if self._store is not None:
            self._group = "dlm " + exact_hash(mesh.corners, mesh.A, mesh.B, mesh.e, mesh.chord, mesh.gamma,
                                              mesh.tan_sweep, mesh.symmetry, mesh.ground_z, float(mach),
                                              np.asarray(self._rec), np.asarray(self._gam))

    @cached_property
    def D0(self) -> np.ndarray:
        """Steady part (horseshoe vortices)."""
        gam = self._gam
        nrm = np.stack([np.zeros_like(gam), -np.sin(gam), np.cos(gam)], axis=1)
        return steady_aic(self.mesh, self.mach, self._rec, nrm)

    @cached_property
    def blocks(self) -> list:
        """Kernel weights of the boxes and of their images (symmetry plane, ground)."""
        return [_PairBlock(self._rec, self._gam, m, f) for m, f in [(self.mesh, 1.0)] + self.mesh.images()]

    def aic(self, k: float, bref: float) -> np.ndarray:
        """Normalwash AIC ``D(k)`` with ``k = w * bref / U``."""
        key = round(float(k) / bref, 14)
        if key in self._cache:
            return self._cache[key]
        wu = float(k) / bref
        if self._store is not None:
            D = self._store.get("matrices", self._group, wu)
            if D is not None:
                D = self._cache[key] = hold_plane_boxes(D, self.mesh)
                return D
        D = self.D0.astype(complex)
        for blk in self.blocks:
            D = D + blk.increment(wu, self.mach)
        D = self._cache[key] = hold_plane_boxes(D, self.mesh)
        if self._store is not None:
            self._store.put(self._group, wu, D)
        return D

    def clear_cache(self):
        self._cache.clear()
