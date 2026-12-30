"""Lifting (non-symmetric) TSD mean flow: angle of attack and camber.

:class:`flaap.aero.tsd.TSDSolver` solves the nonlinear steady flow only for
the symmetric thickness problem (zero incidence); lift enters linearly.
:class:`LiftingTSDSolver` removes that restriction.  The steady mean flow
about a wing at angle of attack ``alpha`` with thickness *and* camber is
solved with the full TSD nonlinearity on both surfaces, so the upper- and
lower-surface shocks move with incidence.  The time-linearised flutter
problem is then solved about that non-symmetric mean flow.

Formulation (upper / lower fields on one half grid)
---------------------------------------------------
The domain ``z >= 0`` carries the upper potential ``U(x, y, z) = phi(x, y, z)``.
The mirrored lower potential ``L(x, y, zeta) = phi(x, y, -zeta)`` lives on the
same half grid.  The TSD equation is invariant under ``z -> -z``, so ``U``
and ``L`` each satisfy it with their own coefficient
``A = 1 - M^2 - (g+1) M^2 phi_x`` and their own Murman switches.  They are
coupled only on ``z = 0``:

* **Wing** (thin-wing boundary conditions on the mean plane):

  - upper: ``U_z = dz_u/dx = t'/2 + z_c' - alpha``
  - lower: ``L_zeta = -dz_l/dx = t'/2 - z_c' + alpha``

  with ``alpha -> alpha + jig_slope(x, y)`` for a surface with a jig shape
  (incidence + twist(y) - z_c'(x, y)).

* **Off the wing, upstream and outboard:** ``U = L`` (continuity), and the
  upper and lower half-cell flux balances are added, so the normal flux is
  continuous.
* **Wake:** normal flux is continuous (summed half cells).  The jump
  ``U - L`` is convected from the trailing edge:
  ``(U-L)(x) = (U-L)_TE exp(-i kbar (x - x_TE))``.  This keeps the pressure
  continuous and carries the Kutta condition (``kbar = 0`` in the steady
  problem: constant circulation jump).

Pressures: ``Cp_u = -2 U_x``, ``Cp_l = -2 L_x``.  Jump:
``dCp = Cp_l - Cp_u = 2 (U - L)_x``, and in the unsteady problem
``2 [(U1 - L1)_x + i kbar (U1 - L1)]``.  The antisymmetric part
``(U1 - L1)/2`` therefore plays the role of the potential of the symmetric
solver.  The generalised forces, ``dCp`` and the trailing-edge potential of
:class:`TSDSolver` are reused unchanged.

Checks:

* With ``alpha = 0`` and no camber, ``U = L``: the steady flow and the GAFs
  equal those of :class:`TSDSolver` to round-off.
* At small incidence, ``CL / alpha`` tends to the linear (``k = 0``)
  lifting solution.
* ``alpha -> -alpha`` swaps the upper and lower surfaces.

Unknowns are ordered plane by plane, ``[U_i, L_i]``, so the block-banded
elimination of :mod:`flaap.aero.tsd` still applies, with planes of size
``2 ny nz``: about 8 times the dense work and 4 times the memory of the
symmetric solver.

Limitations (in addition to those of :mod:`flaap.aero.tsd`):

* inviscid, so shocks are usually stronger and further aft than in
  experiments, especially for thick sections or large incidence;
* thin-wing boundary conditions on ``z = 0``: incidence, twist and camber of the
  jig shape (``Surface.jig_slope``) enter the slopes, not the grid;
* one thickness distribution for the whole span (``tsd_thickness``) unless ``sections=`` gives sections that
  vary linearly along the span (:mod:`flaap.aero.sections`; slopes only, no grid deformation);
* the shock is frozen in the time-linearised problem.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..notices import say
from .tsd import (PTC_DIVERGE_STEPS, SWITCH_FREEZE_RES, SteadyResult, TSDSolver, _block_solve, _hold_limit,
                  _ptc_diverging, _ptc_stalled, _switch_key, cp_critical, naca4_thickness)

# Grid sequencing (``LiftingTSDSolver.steady(grid_sequencing=...)``): the coarse grid has half the chordwise and
# spanwise wing nodes and is not used below these counts.
SEQ_MIN_NCHORD = 16
SEQ_MIN_NSPAN = 4

__all__ = ["LiftingTSDSolver", "LiftingSteadyResult", "naca4_camber", "naca4_section",
           "shock_positions"]


# ---------------------------------------------------------------- sections
SECTIONS_CAMBER_CONFLICT = ("The sections give a camber and a camber line is given as well (camber function or "
                            "surface mean line): keep one of them.")
CAMBER_CONFLICT = ("Both the Airfoil camber line and the airfoil mean line of the surface give a camber: keep "
                   "one of them.")


def naca4_camber(m: float, p: float) -> Callable:
    """NACA 4-digit mean line ``z_c/c`` (max camber ``m`` at ``p``) with ``.slope``."""
    m, p = float(m), float(p)

    def zc(xi):
        xi = np.asarray(xi, float)
        if m == 0.0:
            return np.zeros_like(xi)
        return np.where(xi < p, m / p ** 2 * (2 * p * xi - xi ** 2),
                        m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * xi - xi ** 2))

    def slope(xi):
        xi = np.asarray(xi, float)
        if m == 0.0:
            return np.zeros_like(xi)
        return np.where(xi < p, 2 * m / p ** 2 * (p - xi), 2 * m / (1 - p) ** 2 * (p - xi))

    zc.slope = slope
    zc.m, zc.p = m, p
    return zc


def naca4_section(code: str):
    """``'2412'`` -> (thickness callable, camber callable or None)."""
    code = str(code).lower().removeprefix("naca")
    if len(code) != 4 or not code.isdigit():
        raise ValueError(f"not a NACA 4-digit code: {code!r}")
    m, p, tc = int(code[0]) / 100.0, int(code[1]) / 10.0, int(code[2:]) / 100.0
    if m > 0 and p == 0:
        raise ValueError(f"NACA {code}: camber without a camber position")
    return naca4_thickness(tc), (naca4_camber(m, p) if m > 0 else None)


def shock_positions(xi, cp, cp_star, min_jump: float = 0.05):
    """Shock chord fraction and Cp jump per strip.

    A shock is a recompression from ``Cp < Cp*`` to ``Cp > Cp*`` along the chord
    (the Murman shock-point operator spreads it over 1-3 nodes).  The position
    is the midpoint of the steepest node interval of the strongest such
    recompression.  ``xi, cp``: (nspan, nchord).  Returns ``(x_s, dcp)``, each
    (nspan,), with NaN / 0 where there is no shock.
    """
    xi = np.asarray(xi, float)
    cp = np.asarray(cp, float)
    ns, nc = cp.shape
    xs = np.full(ns, np.nan)
    jump = np.zeros(ns)
    for j in range(ns):
        c = cp[j]
        best = (0.0, None)
        for i in np.nonzero((c[:-1] < cp_star) & (c[1:] >= cp_star))[0]:
            lo, hi = max(i - 1, 0), min(i + 3, nc - 1)
            dj = float(c[hi] - c[lo])
            if dj > best[0]:
                k = lo + int(np.argmax(np.diff(c[lo:hi + 1])))
                best = (dj, 0.5 * (xi[j, k] + xi[j, k + 1]))
        if best[1] is not None and best[0] >= min_jump:
            jump[j], xs[j] = best
    return xs, jump


# ---------------------------------------------------------------- results
@dataclass
class LiftingSteadyResult(SteadyResult):
    phi_lower: np.ndarray = None       # (NU, NY, NZ) mirrored lower potential L
    cp_lower: np.ndarray = None        # (nspan, nchord) lower-surface Cp = -2 L_x
    xi: np.ndarray = None              # (nspan, nchord) chord fraction of the wing nodes
    alpha_deg: float = 0.0
    cl: np.ndarray = None              # (nspan,) section lift coefficient
    CL: float = np.nan                 # half-wing lift coefficient (planform area)
    shock_upper: np.ndarray = None     # (nspan,) x/c, NaN = none
    shock_lower: np.ndarray = None
    jump_upper: np.ndarray = None      # (nspan,) Cp rise across the shock
    jump_lower: np.ndarray = None
    n_supersonic_lower: int = 0
    switches_lower: np.ndarray = None  # (N,) Murman switches of L (``switches`` holds those of U)

    def table(self) -> str:
        """Per-strip table: y, cl, upper / lower shock x/c."""
        alpha = f"alpha = {self.alpha_deg:g} deg, " if np.isfinite(self.alpha_deg) else ""      # nan: flow of a file
        lines = [f"TSD lifting mean flow: M = {self.mach}, {alpha}"
                 f"CL = {self.CL:.4f}, Cp* = {self.cp_star:.4f}",
                 "      y        cl     x_s/c upper  dCp_s   x_s/c lower  dCp_s"]
        for j in range(self.cl.size):
            lines.append(f"  {self.y[j]:8.4f}  {self.cl[j]:8.4f}   {self.shock_upper[j]:9.3f}  "
                         f"{self.jump_upper[j]:6.3f}   {self.shock_lower[j]:9.3f}  {self.jump_lower[j]:6.3f}")
        return "\n".join(lines)


# ---------------------------------------------------------------- solver
class LiftingTSDSolver(TSDSolver):
    """TSD solver with a lifting (non-symmetric) nonlinear mean flow.

    Same parameters as :class:`flaap.aero.tsd.TSDSolver`, plus:

    alpha_deg : angle of attack [deg] (uniform; positive nose up)
    camber : callable ``z_c(xi)`` (mean line / chord, optional ``.slope``) or None
    sections : :class:`flaap.aero.sections.SectionField` (keyword): thickness and camber per span station; replaces
        ``thickness`` and ``camber`` (giving either as well is an error)
    jig : use the jig shape of ``surface`` (``Surface.jig_slope``: incidence, twist(y) and the root -> tip
        mean line, see :mod:`flaap.geometry`); the local incidence is then ``alpha + incidence + twist(y)``
        and the camber slope varies along the span.  ``camber`` and a surface mean line exclude each other.
    """

    lifting = True

    def __init__(self, surface, mach: float, thickness: Callable | None = None, *,
                 alpha_deg: float = 0.0, camber: Callable | None = None, jig: bool = True, **kw):
        if not np.isfinite(alpha_deg):
            raise ValueError("TSD alpha_deg must be finite")
        sections = kw.get("sections")
        if sections is not None and sections.has_camber and camber is not None:
            raise ValueError(SECTIONS_CAMBER_CONFLICT)
        super().__init__(surface, mach, thickness, **kw)
        self._seq_args = (surface, thickness, camber, jig, dict(kw))      # coarse grid of grid sequencing
        self.alpha_deg = float(alpha_deg)
        self.alpha = np.radians(self.alpha_deg)
        self.camber = camber
        self.jig_slope = None                       # (nspan, nchord) [rad], LE up; None: flat surface
        if jig and getattr(surface, "has_jig", False):
            if camber is not None and surface._camber_pair() is not None:
                raise ValueError(CAMBER_CONFLICT)
            if self._sections_camber and surface._camber_pair() is not None:
                raise ValueError(SECTIONS_CAMBER_CONFLICT)
            eta = self.wing_eta
            self.jig_slope = np.asarray(surface.jig_slope(self.wing_xi, eta[:, None]), float)
        self.elastic_slope = None                   # (nspan, nchord) dz/dx of a static deformation (set_deformation)
        self._deformation = None
        self._masks_cache = {}
        self.background = None                      # mean flow from a file (tsd_background.apply): its description

    # -------------------------------------------------------------- helpers
    @property
    def _sections_camber(self) -> bool:
        return self.sections is not None and self.sections.has_camber

    def _camber_slope(self, xi):
        if self._sections_camber:
            xi = np.asarray(xi, float)
            return self.sections.camber_slope(xi, self.wing_eta.reshape((-1,) + (1,) * (xi.ndim - 1)),
                                              h=self.cell_u * self.gmap)
        c = self.camber
        if c is None:
            return np.zeros_like(xi)
        if hasattr(c, "slope"):
            return np.asarray(c.slope(xi), float)
        h = 1e-6
        return 0.5 * (np.asarray(c(xi + h)) - np.asarray(c(xi - h))) / h

    def surface_slopes(self):
        """(dz_u/dx, dz_l/dx) at the wing nodes, (nspan, nchord)."""
        xi = self.wing_xi
        t = self._thickness_slope(xi)
        c = self._camber_slope(xi)
        a = self.alpha if self.jig_slope is None else self.alpha + self.jig_slope   # jig: incidence + twist - z_c'
        if self.elastic_slope is not None:
            c = c + self.elastic_slope
        return t + c - a, -t + c - a

    def set_deformation(self, mode_funcs, eta) -> None:
        """Static deformation ``z = sum eta_i h_i(x, y)`` of the wing in the steady flow (zero: none).  Like
        incidence it only enters the slopes; the last solution is kept for ``steady(warm_start=True)``."""
        eta = np.asarray(eta, float)
        if not np.isfinite(eta).all():
            raise ValueError("TSD deformation must be finite")
        self._mean = None
        self._deformation = self.elastic_slope = None
        if np.any(eta):
            HX = self._eval_modes(mode_funcs, self.wing_x, self.wing_y[:, None] * np.ones(self.nchord))[1]
            self._deformation = (list(mode_funcs), eta.copy())
            self.elastic_slope = HX @ eta

    def steady_forces(self, mode_funcs) -> np.ndarray:
        """``F_i = int int h_i dCp dA`` of the mean flow over the half wing (the convention of
        ``generalized_forces``, whose value at ``k = 0`` is the derivative with respect to the deflections)."""
        st = self.mean_flow
        jump = 0.5 * (st.phi - st.phi_lower)[self.iw0:self.iw1 + 1, :self.nspan, 0].T
        return self._integrate_jump(0.0, list(mode_funcs), jump[..., None], jump[:, -1:]).sum(0)[:, 0].real

    @property
    def trivial(self) -> bool:
        """No thickness, camber, incidence or jig shape: the mean flow is zero."""
        return (self.viscous is None and self.thickness is None and self.camber is None and self.alpha == 0.0
                and self.jig_slope is None and self.elastic_slope is None and (self.sections is None or not (self.sections.has_thickness or self.sections.has_camber)))

    @property
    def symmetric_mean(self) -> bool:
        """At zero incidence/camber (and a flat jig), U0=L0 and the perturbation is antisymmetric."""
        if self.background is not None:
            return self.background["symmetric"]
        return (self.camber is None and self.alpha == 0.0 and self.jig_slope is None and self.elastic_slope is None
                and not self._sections_camber)

    def _masks(self, fv):
        key = fv.tobytes()
        if key not in self._masks_cache:
            I, J, K = self._I, self._J, self._K
            z0 = K == 0
            wing0 = z0 & self.wing2d[I, J]
            wake0 = z0 & self.wake2d[I, J]
            lcont = z0 & ~wing0                      # L rows: continuity / wake jump
            m = SimpleMasks(
                mU=fv.astype(float),                 # U rows: own FV balance ...
                msum=(fv & lcont).astype(float),     # ... plus the lower half cell
                mL=(fv & ~lcont).astype(float),      # L rows: own FV balance
                bL=(~fv & ~lcont).astype(float),     # L rows: far-field condition
                lcont=lcont, wake0=wake0)
            self._masks_cache = {key: m}
        return self._masks_cache[key]

    def _continuity(self, kbar: float, masks):
        """Rows ``C`` (N x N) acting on the jump ``U - L`` on the z = 0 plane
        off the wing: ``U - L = 0``.  Wake: ``J_i - J_{i-1} exp(-i kbar dx) = 0``."""
        sc = self.bc_scale
        u = self._pml_coords()[0] if (self.pml and kbar > 0) else self.u
        I, J = self._I, self._J
        off = np.nonzero(masks.lcont & ~masks.wake0)[0]
        wk = np.nonzero(masks.wake0)[0]
        jn = J[wk]
        ph = np.exp(-1j * kbar * self.b[jn] * (u[I[wk]] - u[I[wk] - 1]))
        rows = np.r_[off, wk, wk]
        cols = np.r_[off, wk, self._node(I[wk] - 1, jn, 0)]
        vals = np.r_[np.full(off.size + wk.size, sc, complex), -sc * ph]
        C = sp.csr_matrix((vals, (rows, cols)), shape=(self.N, self.N))
        return C if kbar > 0 else C.real.tocsr()

    def _solve2(self, Kmat, rhs):
        """Solve the coupled (U, L) system, unknowns [U; L]."""
        N = self.N
        if self.linear_solver == "splu":
            lu = spla.splu(Kmat.tocsc())
            return lu.solve(np.asarray(rhs))
        NU = self.shape[0]
        P = self.shape[1] * self.shape[2]
        base = np.arange(P)
        perm = np.concatenate([np.r_[i * P + base, N + i * P + base] for i in range(NU)])
        Kp = Kmat.tocsr()[perm][:, perm]
        xp = _block_solve(Kp, np.asarray(rhs)[perm], 2 * P, NU, self.max_bytes)
        x = np.empty_like(xp)
        x[perm] = xp
        return x

    def _assemble(self, KU, KL, B, C, masks):
        """Coupled operator from the single-field FV operators ``KU``, ``KL``."""
        dg = sp.diags
        JUU = dg(masks.mU) @ KU + B
        JUL = dg(masks.msum) @ KL
        JLL = dg(masks.mL) @ KL + dg(masks.bL) @ B - C
        return sp.bmat([[JUU, JUL], [C, JLL]], format="csr")

    # ------------------------------------------------------ grid sequencing
    def _coarse_solver(self):
        """The same problem on the grid with half the wing nodes (``None`` below SEQ_MIN_NCHORD / SEQ_MIN_NSPAN).
        Far-field extents are the same; ``dz1`` given explicitly is scaled with the chordwise cell."""
        nc, ns = self.nchord // 2, (self.nspan + 1) // 2
        if nc < SEQ_MIN_NCHORD or ns < SEQ_MIN_NSPAN:
            return None
        surface, thickness, camber, jig, kw = self._seq_args
        kw = dict(kw, nchord=nc, nspan=ns, viscous=None)      # start of the inviscid part only
        if kw.get("dz1") is not None:
            kw["dz1"] = float(kw["dz1"]) * self.nchord / nc
        coarse = type(self)(surface, self.mach, thickness, alpha_deg=self.alpha_deg, camber=camber, jig=jig, **kw)
        if self._deformation is not None:
            coarse.set_deformation(*self._deformation)
        return coarse

    def _xi_ext(self):
        """Chord fraction of the u lines, extended up- and downstream (x = LE(y) + chord(y) xi on every grid)."""
        return (self.u - self.u_le) * self.gmap

    def interpolate_from(self, coarse, X):
        """Initial guess ``[U; L]`` on this grid from the coarse-grid solution ``X`` (trilinear in the extended
        chord fraction, y and z, which give the same physical point on both grids; clipped at the coarse grid's
        outer boundary)."""
        from scipy.interpolate import RegularGridInterpolator
        axes = (coarse._xi_ext(), coarse.eta, coarse.zeta)
        q = [np.clip(v, a[0], a[-1]) for v, a in zip((self._xi_ext(), self.eta, self.zeta), axes)]
        pts = np.stack(np.meshgrid(*q, indexing="ij"), axis=-1).reshape(-1, 3)
        Nc = coarse.N
        return np.concatenate([RegularGridInterpolator(axes, F.reshape(coarse.shape))(pts)
                               for F in (X[:Nc], X[Nc:])])

    # ---------------------------------------------------------------- steady
    def set_alpha(self, alpha_deg: float) -> None:
        """Change the incidence, keeping the operators and the last solution
        (used as the initial guess by ``steady(warm_start=True)``)."""
        if not np.isfinite(alpha_deg):
            raise ValueError("TSD alpha_deg must be finite")
        self.alpha_deg = float(alpha_deg)
        self.alpha = np.radians(self.alpha_deg)
        self._mean = None

    def steady(self, tol: float = 1e-9, maxiter: int = 40, verbose: bool | None = None,
               freeze_after: int = 25, warm_start: bool = False, ptc: bool = True,
               ptc_maxiter: int = 150, ptc_cfl0: float = 100.0,
               grid_sequencing="auto") -> LiftingSteadyResult:
        """Nonlinear lifting steady flow (thickness + camber + incidence).

        Newton's method with sonic-switch updates and a backtracking line
        search.  ``warm_start`` starts from the previous solution of this
        solver (incidence sweeps).  If that does not converge within
        ``maxiter`` iterations or the line search stalls (four steps with
        lambda < 0.1: strong shocks that must travel many cells, the switches
        chatter; with ``flux_scheme eo`` only when the residual stands still as
        well), the solve is restarted from rest with pseudo-transient
        continuation (always from rest: started from a converged sharp-shock
        state of another incidence the first pseudo-time steps blow up): a local
        pseudo-time term ``J_ii / CFL`` on the flow-equation rows, CFL grown
        by switched evolution relaxation (CFL ~ R0 / R), switches updated
        every step and frozen only once the residual is below 1e-4 (the
        Newton line search holds them below the same residual).  Early
        steps behave like implicit time marching (the shock moves to its
        place), late ones like Newton (quadratic convergence).

        Grid sequencing (``grid_sequencing``): on a fine grid the shock must travel many cells from rest, and
        Newton's line search stalls on the switch changes (TM-4227 wing, M 0.896, alpha 5.3 deg, 96 x 24 wing
        nodes: 7 steps, |R|/|R0| 1.6e-2; the PTC restart from rest then diverged).  With ``'auto'`` (default) a
        Newton solve from rest that fails is repeated from the solution of the same problem on the grid with half
        the wing nodes (:meth:`interpolate_from`; the coarse solve may sequence again), before the PTC fallback;
        converging solves are unchanged.  ``True`` always starts from the coarse solution, ``False`` never.
        A pseudo-time history whose residual keeps growing is stopped (``tsd._ptc_diverging``), and a solve that
        does not converge returns the iterate with the smallest residual, ``converged`` False."""
        if self.background is not None:             # the flow of a file: nothing to solve
            return self._mean
        verbose = self.verbose if verbose is None else verbose
        self._validate_steady_inputs(tol, maxiter, ptc_maxiter, ptc_cfl0)
        if grid_sequencing not in ("auto", True, False):
            raise ValueError("TSD grid_sequencing must be 'auto', True or False")
        if self.symmetric_mean:
            # Exact symmetry reduction: solve N unknowns instead of 2N. Rebuild
            # the lifting result and warm-start state for a subsequent alpha step.
            st = super().steady(tol=tol, maxiter=maxiter, verbose=verbose, freeze_after=freeze_after,
                                ptc=ptc, ptc_maxiter=ptc_maxiter, ptc_cfl0=ptc_cfl0)
            u = st.phi.ravel()
            self._X_last = np.r_[u, u]
            self._mean = self._result(u, u, st.n_supersonic, st.n_supersonic,
                                      st.converged, st.iterations, st.residuals,
                                      switches=(st.switches, st.switches), held=st.switches_held)
            self._mean.viscous = st.viscous
            return self._mean
        N = self.N
        B, fv = self._bc_rows(0.0, antisym=False)
        B = B.real.tocsr()
        mk = self._masks(fv)
        C = self._continuity(0.0, mk)
        su, sl = self.surface_slopes()
        widx = self.wing_idx.ravel()
        rhsU = self._thickness_rhs()
        rhsL = rhsU.copy()
        # The symmetric part also acts on dual cells straddling the nose.
        lift = self.Vfac_z[widx] * (.5*(su+sl)).ravel()
        rhsU[widx] += lift
        rhsL[widx] -= lift
        interior = self.interior

        def field(phi, mu, rhs):
            p = (self.Du @ phi) / self.b_uf
            dF, Dsw, Af = self._flux_divergence(p, mu)
            return self.Vfac_u * dF + self.Llin @ phi + self._span_flux(phi) - rhs, Dsw, Af

        def switches(phi):
            return ((self._node_A(phi) < 0) & interior).astype(float)

        def parts(X, muU, muL):
            U, L = X[:N], X[N:]
            FU, DU, AU = field(U, muU, rhsU)
            FL, DL, AL = field(L, muL, rhsL)
            RU = mk.mU * FU + mk.msum * FL + B @ U
            RL = mk.mL * FL + mk.bL * (B @ L) + C @ (U - L)
            return np.r_[RU, RL], (DU, AU, DL, AL)

        res0 = max(np.linalg.norm(np.r_[rhsU, rhsL]), 1e-300)
        t0 = time.perf_counter()
        seen = set()                     # switch sets a converged state was reached under
        held = [0]
        best = {"rel": np.inf}           # iterate with the smallest residual (returned if nothing converges)

        def note(line):
            if verbose:
                say(verbose, line)

        def keep(X, muU, muL, rel):
            if rel < best["rel"]:
                best.update(rel=float(rel), X=X.copy(), muU=muU.copy(), muL=muL.copy())

        def recheck(X, muU, muL, R, lin):
            """Re-switch a state converged under (muU, muL) -> (muU, muL, R, lin, rel, ok); a sonic cycle
            is accepted with the differing switches held (see tsd.SONIC_HOLD_MIN)."""
            mU2, mL2 = switches(X[:N]), switches(X[N:])
            n = int(np.abs(mU2 - muU).sum() + np.abs(mL2 - muL).sum())
            key = _switch_key(muU, muL)
            cycle = key in seen or _switch_key(mU2, mL2) in seen
            seen.add(key)
            if n == 0 or (cycle and n <= _hold_limit(muU, muL)):
                if n:
                    held[0] = n
                    R2, _ = parts(X, mU2, mL2)
                    if verbose:
                        say(verbose, f"  TSD lifting: sonic switch cycle, {n} point(s) held at their converged switch "
                                     f"(re-switched residual {np.linalg.norm(R2) / res0:.2e})")
                return muU, muL, R, lin, np.linalg.norm(R) / res0, True
            R2, lin2 = parts(X, mU2, mL2)
            return mU2, mL2, R2, lin2, np.linalg.norm(R2) / res0, False

        def newton(X, maxit, stall_exit):
            muU, muL = switches(X[:N]), switches(X[N:])
            R, lin = parts(X, muU, muL)
            hist = [np.linalg.norm(R) / res0]
            keep(X, muU, muL, hist[-1])
            converged = hist[-1] < tol
            it, small = 0, 0
            while not converged and it < maxit:
                # Line search stalled: hand over to grid sequencing / PTC.  The smooth eo flux has no switches to chatter:
                # small steps that still lower the residual fill the supersonic region (rectangular wing, 5 %, M 0.97,
                # alpha 1 deg: 25 such steps, then quadratic convergence) and are not a stall.
                if stall_exit and small >= 4 and (self.flux_scheme != "eo" or hist[-1] > 0.95 * hist[-5]):
                    break
                it += 1
                DU, AU, DL, AL = lin
                KU = sp.diags(self.Vfac_u) @ DU @ sp.diags(AU / self.b_uf) @ self.Du + self._linear_spatial(X[:N])
                KL = sp.diags(self.Vfac_u) @ DL @ sp.diags(AL / self.b_uf) @ self.Du + self._linear_spatial(X[N:])
                Jm = self._assemble(KU, KL, B, C, mk)
                dX = self._solve2(Jm, -R)
                lam, rn_old = 1.0, np.linalg.norm(R)
                for _ in range(8):
                    trial = X + lam * dX
                    if it > freeze_after or hist[-1] < SWITCH_FREEZE_RES:
                        mU_t, mL_t = muU, muL
                    else:
                        mU_t, mL_t = switches(trial[:N]), switches(trial[N:])
                    Rt, lin_t = parts(trial, mU_t, mL_t)
                    if np.linalg.norm(Rt) < rn_old or lam < 0.05:
                        break
                    lam *= 0.5
                X, muU, muL, R, lin = trial, mU_t, mL_t, Rt, lin_t
                small = small + 1 if lam < 0.1 else 0
                hist.append(np.linalg.norm(R) / res0)
                keep(X, muU, muL, hist[-1])
                if verbose:
                    say(verbose, f"  TSD lifting it {it:2d}: |R|/|R0| = {hist[-1]:.3e}  lam = {lam:.3f}  "
                                 f"supersonic upper/lower = {int(muU.sum())}/{int(muL.sum())}  "
                                 f"({time.perf_counter() - t0:.1f} s)")
                converged = hist[-1] < tol
                if converged:
                    muU, muL, R, lin, hist[-1], converged = recheck(X, muU, muL, R, lin)
            return X, muU, muL, it, hist, converged

        rowmask = np.r_[mk.mU, mk.mL] > 0

        def pseudo_transient(X, maxit):
            muU, muL = switches(X[:N]), switches(X[N:])
            R, lin = parts(X, muU, muL)
            hist = [np.linalg.norm(R) / res0]
            cfl, it, frozen, converged = ptc_cfl0, 0, False, hist[-1] < tol
            while not converged and it < maxit:
                it += 1
                DU, AU, DL, AL = lin
                KU = sp.diags(self.Vfac_u) @ DU @ sp.diags(AU / self.b_uf) @ self.Du + self._linear_spatial(X[:N])
                KL = sp.diags(self.Vfac_u) @ DL @ sp.diags(AL / self.b_uf) @ self.Du + self._linear_spatial(X[N:])
                Jm = self._assemble(KU, KL, B, C, mk)
                # pseudo-time term with the sign of the (Laplacian-like,
                # negative) diagonal: J + diag(J)/CFL damps the Newton step
                dJ = Jm.diagonal()
                sgn = np.sign(np.median(dJ[rowmask])) or -1.0
                floor = 1e-8 * np.abs(dJ[rowmask]).max()
                dJ = np.where(rowmask, np.where(sgn * dJ > floor, dJ, sgn * floor), 0.0)
                rn_old = np.linalg.norm(R)
                for _ in range(6):
                    dX = self._solve2(Jm + sp.diags(dJ / cfl), -R)
                    trial = X + dX
                    mU_t, mL_t = (muU, muL) if frozen else (switches(trial[:N]), switches(trial[N:]))
                    Rt, lin_t = parts(trial, mU_t, mL_t)
                    rn = np.linalg.norm(Rt)
                    if rn < 3.0 * rn_old or cfl <= 1e-3:
                        break
                    cfl *= 0.2
                X, muU, muL, R, lin = trial, mU_t, mL_t, Rt, lin_t
                hist.append(rn / res0)
                if np.isfinite(hist[-1]):
                    keep(X, muU, muL, hist[-1])
                cfl = float(np.clip(cfl * np.clip(rn_old / max(rn, 1e-300), 0.3, 4.0), 1e-3, 1e12))
                frozen = frozen or hist[-1] < SWITCH_FREEZE_RES or _ptc_stalled(hist)
                if verbose:
                    say(verbose, f"  TSD lifting PTC it {it:3d}: |R|/|R0| = {hist[-1]:.3e}  CFL = {cfl:.2e}  "
                                 f"supersonic upper/lower = {int(muU.sum())}/{int(muL.sum())}  "
                                 f"({time.perf_counter() - t0:.1f} s)")
                converged = hist[-1] < tol
                if converged:
                    muU, muL, R, lin, hist[-1], converged = recheck(X, muU, muL, R, lin)
                    frozen = converged
                elif not np.isfinite(hist[-1]) or _ptc_diverging(hist):
                    note(f"  TSD lifting PTC: the residual grew for {PTC_DIVERGE_STEPS} steps "
                                 f"(|R|/|R0| = {hist[-1]:.3e}); pseudo-time stepping stopped")
                    break
            return X, muU, muL, it, hist, converged

        def coarse_start():
            """Initial guess from the solution on the grid with half the wing nodes (None if it fails)."""
            cs = self._coarse_solver()
            note(f"  TSD lifting: grid sequencing, solving on the coarse grid {cs.nchord} x {cs.nspan} "
                         f"(wing nodes chordwise x spanwise) first")
            rc = cs.steady(tol=tol, maxiter=maxiter, verbose=verbose, freeze_after=freeze_after, ptc=ptc,
                           ptc_maxiter=ptc_maxiter, ptc_cfl0=ptc_cfl0, grid_sequencing="auto")
            if not rc.converged:
                note(f"  TSD lifting: coarse grid {cs.nchord} x {cs.nspan} not converged; not used")
                return None
            note(f"  TSD lifting: coarse grid {cs.nchord} x {cs.nspan} CL = {rc.CL:.4f} "
                         f"({rc.iterations} iterations); interpolated to {self.nchord} x {self.nspan}")
            return self.interpolate_from(cs, cs._X_last)

        can_coarsen = (grid_sequencing is not False and self.nchord // 2 >= SEQ_MIN_NCHORD
                       and (self.nspan + 1) // 2 >= SEQ_MIN_NSPAN)
        X0 = np.zeros(2 * N)
        if warm_start and getattr(self, "_X_last", None) is not None:
            X0 = self._X_last.copy()
        elif grid_sequencing is True and can_coarsen:
            Xc = coarse_start()
            X0 = X0 if Xc is None else Xc
            can_coarsen = False
        seq_auto = can_coarsen and grid_sequencing == "auto" and maxiter > 0
        X, muU, muL, it, hist, converged = newton(X0, maxiter, ptc or seq_auto)
        if not converged and seq_auto:
            note(f"  TSD lifting: Newton not converged ({hist[-1]:.1e}); restarting from a coarse-grid "
                         f"solution (grid sequencing)")
            Xc = coarse_start()
            if Xc is not None:
                X, muU, muL, its, h, converged = newton(Xc, maxiter, ptc)
                it += its
                hist += h
        if not converged and ptc:
            if verbose:
                say(verbose, f"  TSD lifting: Newton not converged ({hist[-1]:.1e}); pseudo-transient continuation")
            X, muU, muL, itp, h, converged = pseudo_transient(np.zeros(2 * N), ptc_maxiter)
            it += itp
            hist += h
        if not converged and not hist[-1] <= best["rel"]:
            # keep the best iterate, not the last one of a diverged pseudo-time history
            X, muU, muL = best["X"], best["muU"], best["muL"]
            hist.append(best["rel"])
        if not converged:
            note(f"  TSD lifting: NOT converged after {it} iterations; returning the iterate with the "
                         f"smallest residual |R|/|R0| = {hist[-1]:.2e} (tol {tol:g}), converged False")
        self._X_last = X.copy()
        layer = None
        if self.viscous is not None and np.isfinite(X).all():
            X, (muU, muL), held[0], layer, converged, its, h = self._viscous_steady(X, True, verbose)
            it += its
            hist += h
        res = self._result(X[:N], X[N:], int(muU.sum()), int(muL.sum()), bool(converged), it, hist,
                           switches=(muU.copy(), muL.copy()), held=held[0])
        res.viscous = layer
        self._mean = res
        return res

    def _result(self, U, L, nsu, nsl, converged, it, hist, switches=(None, None),
                held=0) -> LiftingSteadyResult:
        ns = self.nspan
        sl = (slice(self.iw0, self.iw1 + 1), slice(0, ns), 0)
        pxU = ((self.Cu @ U) / self.b_n).reshape(self.shape)
        pxL = ((self.Cu @ L) / self.b_n).reshape(self.shape)
        cpu = -2 * pxU[sl].T
        cpl = -2 * pxL[sl].T
        # section lift: int dCp dx = 2 Lref (U - L)_TE  (dCp = 2 (U - L)_x)
        jump = (U - L).reshape(self.shape)[self.iw1, :ns, 0]
        chord = self.b[:ns] / self.gmap * self.Lref
        cl = 2 * self.Lref * jump / chord
        w = self.strip_width * chord
        CL = float(np.sum(w * cl) / np.sum(w))
        cps = self.sonic_cp if self.mach > 0 else np.nan
        xi = self.wing_xi
        su, ju = shock_positions(xi, cpu, cps)
        sw, jl = shock_positions(xi, cpl, cps)
        return LiftingSteadyResult(
            U.reshape(self.shape), cpu, self.wing_x.copy(), self.wing_y.copy(), self.mach,
            nsu, converged, it, hist, cps,
            phi_lower=L.reshape(self.shape), cp_lower=cpl, xi=xi.copy(), alpha_deg=self.alpha_deg,
            cl=cl, CL=CL, shock_upper=su, shock_lower=sw, jump_upper=ju, jump_lower=jl,
            n_supersonic_lower=nsl, switches=switches[0], switches_lower=switches[1], switches_held=held)

    @property
    def mean_flow(self) -> LiftingSteadyResult:
        if self._mean is None:
            if self.trivial:
                z = np.zeros(self.N)
                self._mean = self._result(z, z, 0, 0, True, 0, [])
            else:
                self.steady()
        return self._mean

    # -------------------------------------------------------------- unsteady
    def streamwise_pressure(self,k,bref,h_func):
        """Diagnostic linearization of second-order axial Bernoulli Cp.

        Cp = -2 Dphi - phi_x**2 + M**2 (Dphi)**2, D = dt + dx.
        This omits transverse velocity terms and changes only the reported
        surface pressures, not the equations, GAFs or modal coupling.
        Returns (linear upper, lower), (corrected upper, lower).
        """
        if not callable(h_func):
            raise ValueError("expected one mode function")
        jump, phi = self.unsteady(k,bref,h_func,return_phi=True)
        dp = self._surface_phi(phi)[self.iw0:self.iw1+1,:,0].T
        if self.symmetric_mean:
            up, pu = -.5*jump, dp
        else:
            up, pu = self._upper_cp[...,0], self._upper_perturbation[...,0]
        lo = up+jump
        def corrected(cp,p,steady):
            dt = 1j*(k*self.Lref/bref)*p
            return cp + steady*(-.5*(1-self.mach**2)*cp-dt)
        st = self._mean
        return (up,lo),(corrected(up,pu,st.cp),corrected(lo,pu-2*dp,getattr(st,"cp_lower",st.cp)))

    def unsteady_matrix(self, kbar: float):
        """Coupled time-linearised (U1, L1) operator about the lifting mean flow;
        returns (K, fv) with ``K`` of size 2N, or the N-unknown antisymmetric
        perturbation operator when the mean flow is exactly symmetric."""
        if not np.isfinite(kbar) or kbar < 0:
            raise ValueError("TSD kbar must be finite and nonnegative")
        if self.symmetric_mean:
            return super().unsteady_matrix(kbar)
        st = self.require_converged_mean_flow()
        M2 = self.mach ** 2
        B, fv = self._bc_rows(kbar, antisym=False)
        if kbar == 0:
            B = B.real.tocsr()
        mk = self._masks(fv)
        C = self._continuity(kbar, mk)
        o = self._unsteady_ops() if kbar > 0 else self

        def op(phi0, stored):
            phi0 = phi0.ravel()
            X = self._unsteady_x(phi0, stored, o, kbar)
            return X + self._linear_spatial(phi0, o) + sp.diags(M2 * kbar ** 2 * o.vol_b)

        K = self._assemble(op(st.phi, st.switches), op(st.phi_lower, st.switches_lower), B, C, mk)
        K.eliminate_zeros()
        return K, fv

    def solve_normalwash(self, kbar: float, w: np.ndarray) -> np.ndarray:
        """Solve for the wing normalwash ``w/U`` (nspan*nchord, nrhs).

        Both surfaces move with the thin wing: ``U1_z = w``, ``L1_zeta = -w``.
        Returns the antisymmetric part ``(U1 - L1)/2``, which has the role of
        ``phi1`` in :class:`TSDSolver` (N, nrhs).
        """
        if self.symmetric_mean:
            self._upper_cp = None
            return super().solve_normalwash(kbar, w)
        N = self.N
        Kmat, fv = self.unsteady_matrix(kbar)
        mk = self._masks(fv)
        w = np.asarray(w, complex).reshape(self.nspan * self.nchord, -1)
        idx = self.wing_idx.ravel()
        rhs = np.zeros((2 * N, w.shape[1]), complex)
        rhs[idx] = mk.mU[idx, None] * self.Vfac_z[idx, None] * w
        rhs[N + idx] = -mk.mL[idx, None] * self.Vfac_z[idx, None] * w
        t0 = time.perf_counter()
        if self.viscous is not None:
            X = self._viscous_unsteady(Kmat, fv, rhs, True, kbar)
        else:
            X = self._solve2(Kmat, rhs)
            self._check_unsteady_solution(Kmat, X, rhs, kbar)
        if self.verbose:
            say(self.verbose, f"  TSD lifting unsteady solve kbar={kbar:.4f}: {time.perf_counter() - t0:.2f} s "
                              f"({w.shape[1]} rhs)")
        # A lifting mean generally does not give equal and opposite perturbations.
        self._upper_cp = -0.5 * self.dcp_from_phi(kbar, X[:N])
        self._upper_perturbation = self._surface_phi(X[:N])[self.iw0:self.iw1+1].transpose(1,0,2).copy()
        return 0.5 * (X[:N] - X[N:])


@dataclass
class SimpleMasks:
    mU: np.ndarray
    msum: np.ndarray
    mL: np.ndarray
    bL: np.ndarray
    lcont: np.ndarray
    wake0: np.ndarray = field(default=None)
