"""Finite-amplitude periodic forced pitch in lifting EO TSD (classic, Ames and NLR), and its small-amplitude limit
(``linear_pitch``), which also works with a boundary layer.

Use real peak phasors x(t) = x0 + Re(sum xj exp(i j omega t)). Project
the nonlinear flux onto the mean and retained harmonics. Solve the
increments about a converged steady field. No change is made to the
stored mean, so a subsequent small-signal solve remains independent.
"""
from dataclasses import dataclass

import numpy as np


@dataclass
class PeriodicPressure:
    upper: np.ndarray   # [harmonic, span, chord], including corrected mean
    lower: np.ndarray
    history: list
    phases: int


def _basis(order, phases):
    theta = 2*np.pi*np.arange(phases)/phases
    synthesis = np.exp(1j*np.outer(np.arange(order+1), theta))
    analysis = synthesis.conj().T * (2./phases)
    analysis[:, 0] *= .5
    return synthesis, analysis


def _remainder(s, base, perturbation):
    """Exact nonlinear flux minus the base flux and its EO linearization."""
    sonic = (1.-s.mach**2)/s.beta_x
    gap = base[:, None]-sonic
    p = perturbation
    coeff = -.5*s.beta_x
    full = coeff*p**2
    # Subtract analytically on intervals where the split does not change.
    shifted = np.where(gap > 0, full-coeff*np.minimum(gap+p, 0.)**2,
                       coeff*np.maximum(gap+p, 0.)**2)
    return full, shifted


def _transverse_remainder(s, ops, d, synthesis, analysis):
    """Quadratic span flux left after the two-field Jacobian has been applied.

    Each harmonic has its own differential operators. Recover real slopes
    before multiplying; contract the projected products with face areas
    at the output frequency. The mean uses the unstretched grid.
    """
    def slopes(name):
        phasors = np.column_stack([getattr(o, name) @ d[:, j] for j,o in enumerate(ops)])
        return (phasors @ synthesis).real

    y = slopes("yu")
    ux = (y*y) @ analysis
    uy = (y*slopes("xu")) @ analysis
    del y
    eta = (slopes("xy")*slopes("yy")) @ analysis
    return np.column_stack([
        o.balance_u @ (s.G*ux[:,j] - s.H*o.shear_u*uy[:,j])
        + o.balance_y @ (s.H*eta[:,j]) for j,o in enumerate(ops)])


def _factored_solve(s, K):
    """Order both halves as one volume, with adjacent surface planes."""
    from scipy.sparse.linalg import splu
    from .tsd import _nd_order
    volume = np.arange(s.N).reshape(s.shape)
    joined = np.concatenate((volume[:, :, ::-1]+s.N, volume), axis=2)
    perm = joined.ravel()[_nd_order(joined.shape)]
    op = K[perm][:, perm].tocsc()
    lu = splu(op, permc_spec="NATURAL", diag_pivot_thresh=s.pivot_thresh,
              options={"SymmetricMode": True})

    def solve(rhs):
        answer = np.empty(rhs.shape, dtype=K.dtype)
        answer[perm] = lu.solve(np.ascontiguousarray(rhs[perm]))
        return answer
    return solve


def linear_pitch(s, k, bref, pitch_axis_x, amplitude_deg):
    """Small-amplitude limit of :func:`periodic_pitch`: the time-linearised response about the converged mean flow,
    times the amplitude.  The mean is the steady flow itself and there are no higher harmonics.  A mean flow with a
    boundary layer (``viscous``) is allowed: the layer then responds too."""
    if not np.isfinite([k, bref, pitch_axis_x, amplitude_deg]).all() or min(k, bref, amplitude_deg) <= 0:
        raise ValueError("Check frequency, length and pitch amplitude")
    if getattr(s, 'symmetric_mean', True):
        raise ValueError("Forced pitch requires a two-field lifting mean")
    mean = s.require_converged_mean_flow()
    amp = np.deg2rad(amplitude_deg)
    up, lo = s.unsteady_surfaces(k, bref, lambda x, y: (amp*(pitch_axis_x-x), -amp*np.ones_like(x)))
    return PeriodicPressure(np.stack([mean.cp.astype(complex), up]), np.stack([mean.cp_lower.astype(complex), lo]),
                            [float(s.last_linear_residual)], 0)


def periodic_pitch(s, k, bref, pitch_axis_x, amplitude_deg, *, order=2, phases=32,
                   tol=1.e-6, maxiter=35, callback=None, reuse_lu=False):
    """Prescribed nose-up pitch about a spanwise axis, small-angle kinematics.

    This solves truncated harmonic balance, not a time-marching initial
    value problem. The relative residual uses the fundamental forcing
    norm for every retained increment including the mean. Pressure
    harmonics are physical Cp amplitudes, not per-degree derivatives.
    Set reuse_lu=True to store a sparse factorization per harmonic.
    This option trades memory for speed and bypasses the block solver.
    """
    if s.flux_scheme != 'eo' or s.mach <= 0:
        raise ValueError("Periodic pitch requires EO flux and nonzero Mach")
    if getattr(s, 'symmetric_mean', True):
        raise ValueError("Periodic pitch requires a two-field lifting mean")
    if (not all(isinstance(n, (int, np.integer)) for n in (order, phases, maxiter))
            or order < 1 or phases < 3*order+1 or maxiter < 1 or not 0 < tol < 1
            or not np.isfinite([k, bref, pitch_axis_x, amplitude_deg]).all()
            or min(k, bref, amplitude_deg) <= 0):
        raise ValueError("Check frequency, length, pitch amplitude, harmonics and phase resolution")
    if getattr(s, 'viscous', None) is not None:
        raise ValueError("Periodic pitch of finite amplitude has no boundary-layer coupling: use linear_pitch")
    mean = s.require_converged_mean_flow()
    synthesis, analysis = _basis(order, phases)
    kbar = k*s.Lref/bref
    amp = np.deg2rad(amplitude_deg)
    wash = amp*(-1. + 1j*kbar*(pitch_axis_x-s.wing_x)/s.Lref)
    matrices, masks, ops = [], [], []
    for j in range(order+1):
        K, fv = s.unsteady_matrix(j*kbar)
        matrices.append(K)
        masks.append(s._masks(fv))
        ops.append(s._unsteady_ops() if j else s)
    force = np.zeros((2*s.N, order+1), complex)
    idx = s.wing_idx.ravel()
    force[idx, 1] = masks[1].mU[idx]*s.Vfac_z[idx]*wash.ravel()
    force[s.N+idx, 1] = -masks[1].mL[idx]*s.Vfac_z[idx]*wash.ravel()
    scale = np.linalg.norm(force)
    x = np.zeros_like(force)
    factors = [_factored_solve(s, K) for K in matrices] if reuse_lu else None

    def solve(j, rhs):
        if not j:
            rhs = rhs.real
        return factors[j](rhs) if factors else s._solve2(matrices[j], rhs)

    x[:, 1] = solve(1, force[:, 1])

    def flux_correction(phi, d):
        p0 = (s.Du @ phi.ravel())/s.b_uf
        modes = np.column_stack([(o.Du @ d[:, j])/o.b_uf for j, o in enumerate(ops)])
        full, neg = _remainder(s, p0, (modes @ synthesis).real)
        a, b = full @ analysis, neg @ analysis
        correction = np.column_stack([
            o.Vfac_u*(o.DivU @ (a[:, j]-b[:, j])+o.DivUs @ b[:, j])
            for j, o in enumerate(ops)])
        if s.G or s.H:
            correction += _transverse_remainder(s, ops, d, synthesis, analysis)
        return correction

    history = []
    cache = []
    for iteration in range(maxiter+1):
        ru = flux_correction(mean.phi, x[:s.N])
        rl = flux_correction(mean.phi_lower, x[s.N:])
        r = -force.copy()
        for j, (K, mk) in enumerate(zip(matrices, masks)):
            r[:, j] += K @ x[:, j]
            r[:s.N, j] += mk.mU*ru[:, j]+mk.msum*rl[:, j]
            r[s.N:, j] += mk.mL*rl[:, j]
        err = float(np.linalg.norm(r)/scale)
        history.append(err)
        if callback:
            callback(iteration, err)
        if err <= tol:
            cp = []
            for offset, steady in ((0, mean.cp), (s.N, mean.cp_lower)):
                p = np.stack([-.5*s.dcp_from_phi(j*kbar, x[offset:offset+s.N, j])[..., 0]
                              for j in range(order+1)])
                p[0] += steady
                cp.append(p)
            return PeriodicPressure(*cp, history, phases)
        if iteration == maxiter or not np.isfinite(err) or err > 1.e4:
            break
        step = np.column_stack([solve(j, -r[:, j]) for j in range(order+1)])
        # Anderson mixing of the preconditioned fixed-point residuals.
        # Use real coefficients so the zero-frequency field stays real.
        cache.append((x+step, step))
        cache = cache[-6:]
        if len(cache) == 1:
            x = cache[0][0]
        else:
            diff = np.column_stack([(d-step).ravel() for _, d in cache[:-1]])
            coef = np.linalg.lstsq(np.vstack((diff.real, diff.imag)),
                                   -np.r_[step.real.ravel(), step.imag.ravel()], rcond=1.e-10)[0]
            x = sum(a*g for a, (g, _) in zip(np.r_[coef, 1-coef.sum()], cache))
    raise RuntimeError(f"Periodic TSD unconverged after {iteration} updates, residual {err:.4g}")
