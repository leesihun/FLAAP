"""Dry friction and hysteresis at a concentrated nonlinear element (hinge, joint, spring).

Element law
    The restoring force of an element of :mod:`flaap.nonlinear_fe` gets a friction part ``T`` in parallel with
    its spring law ``f(delta)``: a spring ``k_t`` in series with a Coulomb slider of limit ``M_f`` (the Jenkins
    element)::

        force = f(delta) + T,    T' = k_t delta'   while |T| < M_f  (stick)
                                 T  = +-M_f        while delta' keeps its sign (slip)

    A freeplay with friction is the freeplay with hysteresis: the loop of one cycle of amplitude ``A`` has the
    area ``4 M_f (A - x_y)`` with the breakaway deflection ``x_y = M_f / k_t``.  Below ``x_y`` the element is
    stuck and the friction is a linear spring ``k_t`` without dissipation.

Time marching
    ``T / M_f`` is a state of the system.  Every combination of a law segment and of stick / slip is then a
    linear system with constant coefficients, marched with its matrix exponential; the instants of
    breakaway (``|T| = M_f``), of sticking (``delta' = 0``) and of the corners of the law are located by
    root finding (:func:`march_exact`).  Smooth laws (cubic) use an adaptive integrator (:func:`march_ivp`).

Describing function
    For ``delta = A sin(wt)`` the first harmonic of ``T`` is ``A (N' sin(wt) + N'' cos(wt))``
    (:func:`jenkins_df`), ``N''`` being the dissipation.  A limit cycle is an amplitude at which the system with
    the complex stiffness ``N(A) = N_law(A) + N' + i N''`` has a root on the imaginary axis
    (:func:`describing_function_lco`).
"""
from __future__ import annotations

import numpy as np
import scipy.linalg as sla
from scipy.optimize import brentq

__all__ = ["jenkins_df", "jenkins_force", "march_exact", "march_ivp", "describing_function_lco",
           "cycle_state"]


# ======================================================================
# element
# ======================================================================
def jenkins_df(A, Mf: float, kt: float):
    """``(N', N'')``: in-phase and quadrature first-harmonic stiffness of the friction force at amplitude ``A``."""
    A = np.atleast_1d(np.asarray(A, float))
    xy = Mf / kt
    r = xy / np.maximum(A, 1e-300)
    slip = r < 1.0
    th = np.arccos(np.clip(1.0 - 2.0 * np.where(slip, r, 1.0), -1.0, 1.0))
    N1 = np.where(slip, kt / np.pi * (th - 0.5 * np.sin(2 * th)), kt)
    N2 = np.where(slip, 4.0 * kt / np.pi * r * (1.0 - r), 0.0)
    return N1, N2


def jenkins_force(delta, Mf: float, kt: float, T0: float = 0.0) -> np.ndarray:
    """Friction force of a sampled deflection history (rate independent: only the sequence matters)."""
    d = np.asarray(delta, float)
    T = np.empty(d.size)
    T[0] = np.clip(T0, -Mf, Mf)
    for i in range(1, d.size):
        T[i] = np.clip(T[i - 1] + kt * (d[i] - d[i - 1]), -Mf, Mf)
    return T


# ======================================================================
# marching
# ======================================================================
#: events inside one output step before the march is declared stalled
MAX_EVENTS = 1000


def _guard(els, diverge):
    """Per element ``(limit, centre)`` of the divergence guard."""
    out = []
    for e in els:
        br = np.atleast_1d(np.asarray(getattr(e.law, "breaks", ()), float))
        half = 0.5 * (br.max() - br.min()) if br.size else 0.0
        ctr = 0.5 * (br.max() + br.min()) if br.size else 0.0
        out.append((diverge * e.scale + half if diverge and np.isfinite(diverge) else np.inf, ctr))
    return np.array(out, float).T


def _bracket(g, step, rem, nsub: int = 8):
    """Bracket ``(a, b)`` of the first ``s`` in ``[0, rem]`` at which ``g`` turns positive (``g(rem) > 0``);
    ``a == b`` when that instant is known.  ``step``: states at the ``nsub`` equal sub-steps, so that a dip
    before the crossing is seen."""
    h = rem / nsub
    vals = [g(xs) for xs in step]
    i = next(k for k in range(1, nsub + 1) if vals[k] > 0)
    a = (i - 1) * h
    return (a, a) if vals[i - 1] >= 0 else (a, i * h)


def march_exact(model, L, t, x0, diverge: float = 1e6):
    """Exact marching of a :class:`flaap.nonlinear_fe.MultiNonlinearAeroelastic` whose laws are piecewise linear.

    Returns ``(X, T, nswitch, stop)``: states, friction forces ``(nt, ne)`` [N m or N], number of events and
    ``None`` or ``(last sample, time)`` when an element left the divergence band."""
    els = model.elements
    ne, n = len(els), L["n"]
    Cs, CDs, BHs, Af = L["Cs"], L["CDs"], L["BHs"], L["A_free"]
    segs = [e.law.segments() for e in els]
    fr = [j for j, e in enumerate(els) if e.friction > 0]
    pos = {j: n + i for i, j in enumerate(fr)}               # place of T_j / M_f,j in the marched vector
    N = n + len(fr) + 1
    tol = [1e-12 * max(float(e.scale), 1e-12) for e in els]
    lim, ctr = _guard(els, diverge)
    dt = float(t[1] - t[0])
    mats, phis = {}, {}

    def mat(key):
        if key not in mats:
            seg, md = key
            Aa = np.zeros((N, N))
            Aa[:n, :n] = Af
            for j in range(ne):
                _, _, sl, m = segs[j][seg[j]]
                Aa[:n, :n] -= sl * np.outer(BHs[j], Cs[j])
                Aa[:n, -1] -= m * BHs[j]
                if j in pos:
                    Aa[:n, pos[j]] = -els[j].friction * BHs[j]
                    if md[j] == 0:
                        Aa[pos[j], :n] = CDs[j] / els[j].breakaway
            mats[key] = Aa
        return mats[key]

    def phi(key):
        if key not in phis:
            phis[key] = sla.expm(mat(key) * dt)
        return phis[key]

    def rate(j, xa):
        """Element rate; at rest the element acceleration decides the direction."""
        v = float(CDs[j] @ xa[:n])
        if v == 0.0:
            a = Af @ xa[:n]
            for i, e in enumerate(els):
                f = float(e.law.moment(Cs[i] @ xa[:n])) + (e.friction * xa[pos[i]] if i in pos else 0.0)
                a = a - BHs[i] * f
            v = float(CDs[j] @ a)
        return v

    X, T = np.zeros((t.size, n)), np.zeros((t.size, ne))
    X[0] = x0
    xa = np.zeros(N)
    xa[:n], xa[-1] = x0, 1.0
    seg = [e.law.segment_of(Cs[j] @ x0, rate(j, xa)) for j, e in enumerate(els)]
    md = [0] * ne                                            # 0 stick (friction unloaded at the start), +-1 slip
    nsw, stop = 0, None
    for k in range(1, t.size):
        rem, full, nev = dt, True, 0
        while True:
            key = (tuple(seg), tuple(md))
            xn = phi(key) @ xa if full else sla.expm(mat(key) * rem) @ xa
            dn = Cs @ xn[:n]
            events = []                                      # (element, kind, side or bound, violation function)
            for j in range(ne):
                lo, hi = segs[j][seg[j]][:2]
                if dn[j] > hi + tol[j]:
                    events.append((j, "corner", hi, lambda y, j=j, b=hi: float(Cs[j] @ y[:n]) - b))
                elif dn[j] < lo - tol[j]:
                    events.append((j, "corner", lo, lambda y, j=j, b=lo: b - float(Cs[j] @ y[:n])))
                if j in pos:
                    p = pos[j]
                    if md[j] == 0 and abs(xn[p]) > 1.0 + 1e-12:
                        s = 1 if xn[p] > 0 else -1
                        events.append((j, "slip", s, lambda y, p=p, s=s: s * float(y[p]) - 1.0))
                    elif md[j] != 0 and md[j] * float(CDs[j] @ xn[:n]) < 0:
                        events.append((j, "stick", 0, lambda y, j=j, s=md[j]: -s * float(CDs[j] @ y[:n])))
            if not events:
                xa = xn
                break
            nev += 1
            if nev > MAX_EVENTS:
                raise RuntimeError(f"time marching with friction stalled at t = {t[k] - rem:.6g} s: {nev} stick / slip "
                                   "or corner events inside one output step; shorten dt or change the initial state")
            Aa = mat(key)
            sub = sla.expm(Aa * (rem / 8))
            path = [xa]
            for _ in range(7):
                path.append(sub @ path[-1])
            path.append(xn)
            best = None
            for j, what, side, g in events:
                a, b = _bracket(g, path, rem)
                r = a if a == b else brentq(lambda s, g=g: g(sla.expm(Aa * s) @ xa), a, b, xtol=1e-14 * dt)
                if best is None or r < best[0]:
                    best = (r, j, what, side)
            tau, j, what, side = best
            if tau > 0:
                xa = sla.expm(Aa * tau) @ xa
            if what == "corner":
                c = Cs[j]
                xa[:n] += (side - c @ xa[:n]) * c / (c @ c)  # onto the corner
                seg[j] = els[j].law.segment_of(side, rate(j, xa))
            elif what == "slip":
                xa[pos[j]] = float(side)
                md[j] = side
            else:
                md[j] = 0
            nsw += 1
            rem -= tau
            full = False
            if rem <= 1e-14 * dt:
                break
        X[k] = xa[:n]
        for j in fr:
            T[k, j] = els[j].friction * xa[pos[j]]
        d = Cs @ xa[:n]
        if not np.all(np.abs(d - ctr) <= lim):               # also catches nan
            stop = (k if np.all(np.isfinite(xa)) else k - 1, float(t[k]))
            break
    return X, T, nsw, stop


def march_ivp(model, L, t, x0, integrator="RK45"):
    """Adaptive integration for laws that are not piecewise linear; the friction force is held at ``+-M_f``."""
    from scipy.integrate import solve_ivp
    els = model.elements
    n, ne = L["n"], len(els)
    Cs, CDs, BHs, Af = L["Cs"], L["CDs"], L["BHs"], L["A_free"]
    Mf = np.array([e.friction for e in els])
    ky = np.array([1.0 / e.breakaway if e.friction > 0 else 0.0 for e in els])

    def rhs(_t, y):
        x, tn = y[:n], np.clip(y[n:], -1.0, 1.0)
        dx = Af @ x
        for j, e in enumerate(els):
            dx = dx - BHs[j] * (float(e.law.moment(Cs[j] @ x)) + Mf[j] * tn[j] + e.damping(CDs[j] @ x))
        dT = ky * (CDs @ x)
        dT[(np.abs(y[n:]) >= 1.0) & (dT * y[n:] > 0)] = 0.0
        return np.r_[dx, dT]
    sol = solve_ivp(rhs, (t[0], t[-1]), np.r_[x0, np.zeros(ne)], t_eval=t, method=integrator, rtol=1e-8,
                    atol=1e-11, max_step=float(t[1] - t[0]), events=model.leaves_band(L))
    if not sol.success:
        raise RuntimeError(sol.message)
    stop = (sol.t.size - 1, float(sol.t_events[0][0])) if sol.status == 1 else None
    return sol.y[:n].T, np.clip(sol.y[n:].T, -1.0, 1.0) * Mf, 0, stop


# ======================================================================
# describing function
# ======================================================================
def cycle_state(model, V: float, rho: float, A: float) -> np.ndarray:
    """State on the describing-function cycle of element amplitude ``A``, at the instant of largest deflection: a
    start for the time marching inside the basin of a cycle that a mere element deflection does not reach."""
    e = model.elements[0]
    L = model.linear(float(V), rho)
    n1, n2 = jenkins_df(A, e.friction, e.k_stick)
    K = complex(e.law.describing_function(np.array([float(A)]))[0] + n1[0], n2[0])
    lam, Y = np.linalg.eig(L["A_free"] - K * np.outer(L["BHs"][0], L["Cs"][0]))
    ok = np.nonzero(lam.imag > 1e-6 * np.abs(lam).max())[0]
    y = Y[:, ok[int(np.argmin(np.abs(lam[ok].real)))]]
    return np.real(y / (L["Cs"][0] @ y) * A)


def describing_function_lco(model, rho: float, velocities, A_max: float | None = None, nA: int = 240,
                            link_tol: float = 0.15):
    """LCO amplitude versus speed of a one-element model with friction (:class:`flaap.nonlinear.DFResult`).

    At every speed the number of growing oscillatory roots of ``A_free - N(A) b c`` is counted over the
    amplitudes; where it changes, the amplitude is refined by bisection.  The cycle is stable when the count falls
    with the amplitude, and ``others_stable`` says whether no other root grows there.  ``K_eq`` / ``K_loss`` are
    the real and the imaginary part of ``N`` at the cycle."""
    from .nonlinear import DFResult, _keep_in_band, flutter_speed_vs_stiffness, link_branches
    if len(model.elements) != 1:
        raise ValueError("the describing function handles one nonlinear element")
    e = model.elements[0]
    if e.c2 > 0:
        raise ValueError("a quadratic damper (c2) needs flaap.harmonic_balance: its force depends on the frequency")
    velocities = np.asarray(velocities, float)
    sysm, ns = model.system, model.system.ns
    w = np.sqrt(np.abs(np.linalg.eigvals(np.linalg.solve(sysm.M, sysm.K))))
    wmin = 0.05 * float(w[w > 1e-6].min())
    A_max = 500 * e.scale if A_max is None else A_max
    lo = 0.5 * min(e.breakaway, float(e.law.scale))
    Ag = np.unique(np.r_[np.geomspace(lo, A_max, nA), e.breakaway * (1 + 1e-9), float(e.law.scale) * (1 + 1e-9)])

    def N(A):
        n1, n2 = jenkins_df(A, e.friction, e.k_stick)
        return e.law.describing_function(np.atleast_1d(A))[0] + n1 + 1j * n2

    Ng = N(Ag)
    rows, shapes = [], []
    for V in velocities:
        L = model.linear(float(V), rho)
        A0, P = L["A_free"], np.outer(L["BHs"][0], L["Cs"][0])

        def grow(K):
            lam = np.linalg.eigvals(A0[None] - np.atleast_1d(K)[:, None, None] * P[None])
            return np.sum((lam.imag > wmin) & (lam.real > 0), axis=1)

        def refine(a1, n1, a2, n2, out):
            while a2 / a1 - 1 > 1e-10:
                am = np.sqrt(a1 * a2)
                nm = int(grow(N(am))[0])
                if nm != n1 and nm != n2:
                    refine(a1, n1, am, nm, out)
                    a1, n1 = am, nm
                elif nm == n1:
                    a1 = am
                else:
                    a2 = am
            out.append((0.5 * (a1 + a2), n1, n2))

        cnt = grow(Ng)
        for i in np.nonzero(np.diff(cnt))[0]:
            hits = []
            refine(Ag[i], int(cnt[i]), Ag[i + 1], int(cnt[i + 1]), hits)
            for Aa, n1, n2 in hits:
                K = complex(N(Aa)[0])
                lam, Y = np.linalg.eig(A0 - K * P)
                ok = np.nonzero(lam.imag > wmin)[0]
                if not ok.size:
                    continue
                i0 = ok[int(np.argmin(np.abs(lam[ok].real)))]
                w0 = float(lam[i0].imag)
                # growing roots above the frequency band of the aerodynamic table do not count
                far = int(np.sum((lam.imag > max(model.omega_band(V), w0)) & (lam.real > 0)))
                rows.append([V, Aa, K.real, w0, float(n2 < n1), float(min(n1, n2) <= far), K.imag])
                shapes.append(Y[:ns, i0] / (e.b @ Y[:ns, i0]) * Aa)
    rows = np.array(rows, float) if rows else np.zeros((0, 7))
    rows, shapes, beyond = _keep_in_band(model, rows, shapes)
    branch = link_branches(rows, velocities, e.K_ref, link_tol)
    f = flutter_speed_vs_stiffness(model, rho, [0.0, e.K_ref], (velocities.min(), velocities.max()),
                                   nV=max(60, velocities.size), all_roots=beyond)
    sh = np.array(shapes).reshape(-1, ns)
    return DFResult(rows[:, 0], rows[:, 1], rows[:, 2], rows[:, 3], rows[:, 4].astype(bool), branch, e.K_ref,
                    f["V_f"][0], f["V_f"][1], rows[:, 5].astype(bool), np.abs(sh), np.angle(sh), model.names,
                    K_loss=rows[:, 6])
