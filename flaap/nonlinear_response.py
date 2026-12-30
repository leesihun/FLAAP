"""Time response of a linear aeroelastic system with concentrated nonlinear elements to any input.

:mod:`flaap.nonlinear` and :mod:`flaap.nonlinear_fe` follow the free motion of a system with freeplay from an
initial deflection (limit cycles).  Here the same elements act while a gust, applied forces, a store release or a
control law drives the aircraft.

Linear part
    Any :class:`flaap.timedomain.StateSpace`, open or closed loop, that has for every element an input
    ``nl:<name>`` (a generalized force along the element) and an output ``nl:<name>`` (its deflection ``y``);
    :func:`element_plant` adds both to an aeroelastic system.  Its stiffness contains the nominal stiffness
    ``K_nom`` of the elements, so that the input is the correction ::

        p = -( f(d_e + y) - f(d_e) + T - K_nom y )

    with the law ``f``, the friction ``T`` (:mod:`flaap.hinge_friction`) and the deflection ``d_e`` that the
    element has in trimmed flight.  Everything is an increment from the trimmed state.  ``d_e`` follows from the
    load the element carries there (``steady``): with freeplay a loaded hinge rests on one side of the gap and a
    gust has to unload it first.

Time marching
    With piecewise-linear laws and friction the system is linear between the instants at which an element passes
    a corner, breaks away or sticks.  Inputs are linear within a step (exact for gust and load histories sampled
    at their corners).  Each of these linear systems keeps its propagators for the steps ``h, h/2, h/4, ... h/2^30``;
    an instant is found by going through them from the largest to the smallest, and the rest of the step is
    composed of them.  There is no integration error; the instants are exact to ``h/2^30``.

    Smooth laws (cubic), quadratic dampers (``Element.c2``, force ``c2 v |v|``) and the actuator limits are held linear
    within a step, with the end value found by iteration: second-order accurate in the step.  The viscous constant
    ``Element.c`` belongs to the damping matrix of the linear system (:func:`flaap.nonlinear_fe.add_dampers`); here it
    only counts in the force the element is reported to carry.
"""
from __future__ import annotations

import numpy as np

from .law_nonlinear import Held
from .timedomain import OutputGroup, StateSpace

__all__ = ["NonlinearResponse", "ResponseDiverged", "element_plant", "equilibrium_deflection", "PREFIX", "FORCE_PREFIX"]

PREFIX = "nl:"                    # output of the linear system: deflection of an element
IN_PREFIX = "nl_in:"              # its input: force of the element (another name: ase.connect joins equal names)
FORCE_PREFIX = "nlm:"             # output: force / moment the element carries
LEVELS = 30
MAX_EVENTS = 5000
MAX_ITER = 60


class ResponseDiverged(ValueError):
    """The response left every sensible size (``time`` [s] of the last good sample)."""

    def __init__(self, text, time=None):
        super().__init__(text)
        self.time = time


# ----------------------------------------------------------------------
# elements
# ----------------------------------------------------------------------
def equilibrium_deflection(law, load: float) -> float:
    """Deflection at which the law carries ``load``; the one nearest to zero where several do (inside a gap)."""
    load = float(load)
    if law.piecewise_linear:
        best = None
        for lo, hi, s, m in law.segments():
            if s != 0.0:
                x = (load - m) / s
                tol = 1e-12 * max(abs(x), float(law.scale))
                cand = x if lo - tol <= x <= hi + tol else None
            else:
                cand = min(max(0.0, lo), hi) if abs(m - load) <= 1e-12 * max(abs(load), law.K * law.scale) else None
            if cand is not None and (best is None or abs(cand) < abs(best)):
                best = cand
        if best is None:
            raise ValueError(f"the element cannot carry the steady load {load:g}")
        return float(best)
    from scipy.optimize import brentq
    f = lambda x: float(law.moment(x)) - load                                          # noqa: E731
    if f(0.0) == 0.0:
        return 0.0
    b = max(float(law.scale), 1e-6)
    for _ in range(80):
        if f(-b) * f(b) < 0:
            return float(brentq(f, -b, b, xtol=1e-14 * b))
        b *= 2.0
    raise ValueError(f"the element cannot carry the steady load {load:g}")


def element_plant(system, elements, V: float, rho: float, gust: bool = True, forces=None) -> StateSpace:
    """State space of ``system`` (:class:`flaap.timedomain.AeroelasticSystem` or its minimum-state twin) with the
    input ``nl_in:<name>`` and the output ``nl:<name>`` of every element.  ``forces``: more generalized-force columns, before them."""
    ns = system.ns
    b = np.stack([np.asarray(e.b, float)[:ns] for e in elements], axis=1)
    names = [PREFIX + e.name for e in elements]
    kept = list(system.groups)
    try:
        system.add_output(OutputGroup(names, stiffness=b.T, elastic=False))
        own = np.zeros((ns, 0)) if forces is None else np.asarray(forces, float)
        ss = system.state_space(V, rho, gust=gust, forces=np.hstack([own, b]))
    finally:
        system.groups[:] = kept
    ss.inputs = list(ss.inputs[:-len(names)]) + [IN_PREFIX + e.name for e in elements]
    return ss


class _Item:
    """One element seen from its trimmed deflection."""

    def __init__(self, e, steady: float = 0.0):
        self.name, self.e = e.name, e
        self.K_nom = float(e.K_nom)
        self.K_ends = (float(e.K_ref), float(e.K_gap))                   # outside and inside the gap
        self.steady = float(steady)
        self.d0 = equilibrium_deflection(e.law, steady)
        f0 = float(e.law.moment(self.d0))
        self.scale = max(float(e.scale), 1e-12)
        self.pl = bool(e.law.piecewise_linear)
        if self.pl:
            law = e.law.shifted(self.d0, -f0)
            self.breaks = np.asarray(law.breaks, float)
            self.seg = law.segments()
        else:
            self.breaks, self.seg = np.zeros(0), [(-np.inf, np.inf, self.K_nom, 0.0)]     # the rest is held, see _held
            self._f0, self._law = f0, e.law
        self.Mf = float(e.friction)
        self.kt = float(e.k_stick) if self.Mf > 0 else 0.0
        self.xy = self.Mf / self.kt if self.Mf > 0 else np.inf
        self.c, self.c2 = float(e.c), float(e.c2)

    def rest(self, y: float, v: float) -> float:
        """Force that is held within a step: what the nominal spring does not carry of a smooth law, and the quadratic
        damper at the rate ``v``."""
        f = 0.0 if self.pl else float(self._law.moment(self.d0 + y)) - self._f0 - self.K_nom * y
        return f + self.c2 * v * abs(v)

    def segment(self, y: float) -> int:
        return int(np.searchsorted(self.breaks, y, side="right"))


# state of the elements: (segments, modes, offsets); mode 0 the contact sticks, +-1 it slips
class _Phase:
    """One linear system: its element rows and the propagators of every combination of element states."""

    def __init__(self, ss: StateSpace, items, held_in, levels: int):
        self.ss, self.items, self.levels = ss, items, levels
        self.A = np.asarray(ss.A, float)
        ip = [ss.inputs.index(IN_PREFIX + it.name) for it in items]
        iw = [ss.inputs.index(n) for n in held_in]
        self.iu = [i for i in range(len(ss.inputs)) if i not in set(ip) | set(iw)]
        B = np.asarray(ss.B, float)
        self.Bu, self.Bp, self.Bw = B[:, self.iu], B[:, ip], B[:, iw]
        self.B = np.hstack([self.Bu, self.Bw, self.Bp])                 # order of the marched inputs
        rows = [ss.outputs.index(PREFIX + it.name) for it in items]
        self.C = np.asarray(ss.C, float)
        D = np.asarray(ss.D, float)
        self.Du, self.Dp, self.Dw = D[:, self.iu], D[:, ip], D[:, iw]
        self.c = self.C[rows]
        self.v = self.c @ self.A                                         # rates: no input acts on them directly
        big = np.max(np.abs(self.c @ self.B), initial=0.0) + np.max(np.abs(D[rows]), initial=0.0)
        if big > 1e-9 * max(np.max(np.abs(self.B)), 1e-300):
            raise ValueError("the deflection of a nonlinear element must not react directly to an input")
        self.cache: dict = {}

    def stiffness(self, seg, mode):
        k = [it.seg[s][2] - it.K_nom + (it.kt if m == 0 else 0.0) for it, s, m in zip(self.items, seg, mode)]
        return np.array(k)

    def constant(self, state):
        """Constant part of the element forces (with the sign of the input ``nl_in:``)."""
        seg, mode, ys = state
        return -np.array([it.seg[s][3] + (0.0 if it.Mf <= 0 else -it.kt * o if m == 0 else m * it.Mf)
                          for it, s, m, o in zip(self.items, seg, mode, ys)])

    def props(self, state, h: float):
        """``(E, G1, G2)`` of the steps ``h / 2^l``, index ``levels - l``: ``x + E x + G1 u + G2 u'``."""
        key = (state[0], state[1], float(f"{h:.12e}"))
        got = self.cache.get(key)
        if got is not None:
            return got
        if len(self.cache) > 400:
            self.cache.clear()
        A = self.A - (self.Bp * self.stiffness(state[0], state[1])) @ self.c
        s = h / 2.0 ** self.levels
        n = A.shape[0]
        extra = max(0, int(np.ceil(np.log2(max(np.linalg.norm(A, 1) * s, 1e-300) / 1e-3))))
        s /= 2.0 ** extra
        As = A * s
        E, G1, G2 = np.zeros((n, n)), np.zeros_like(self.B), np.zeros_like(self.B)
        P, R = np.eye(n), self.B * s                                     # Taylor series of the smallest step
        for i in range(1, 7):
            P = P @ As / i
            E += P
            G1 += R / i if i == 1 else R
            G2 += R * s / (i + 1)
            R = As @ R / (i + 1)
        out = []
        for l in range(extra + self.levels + 1):
            if l >= extra:
                out.append((E, G1, G2))
            G2 = G2 + E @ G2 + G2 + s * G1                               # Phi G2 + G2 + s G1
            G1 = G1 + E @ G1 + G1
            E = E @ E + 2.0 * E
            s *= 2.0
        self.cache[key] = out
        return out


class NonlinearResponse:
    """``ss`` (one linear system, or a list: the phases of a run with the same states) with ``elements``
    (:class:`flaap.nonlinear_fe.Element`).

    ``steady``: load each element carries in trimmed flight (default: none).  ``commands``: names of actuator commands behind
    a limiter; ``ss`` then has the inputs ``<cmd>__in`` and the outputs ``<cmd>__out``, ``limit`` and ``rate`` are the
    largest command and command rate (:func:`flaap.ase.simulate_limited`).

    ``inputs``, ``outputs``, ``B``, ``n``, ``index``, ``eig`` and :meth:`simulate` are those of a ``StateSpace``, so
    the gust functions of :mod:`flaap.gust` take it in its place; ``eig`` is that of the system with the nominal
    stiffness, followed by those with the outer stiffness and with the stiffness inside the gaps (so that the time step
    fits the fastest of them and the record the slowest).  More outputs than ``ss``: ``nlm:<name>``, the force or moment each element carries (total); its
    deflection ``nl:<name>`` is total as well.
    """

    def __init__(self, ss, elements, steady=None, commands=(), limit=None, rate=None, levels: int = LEVELS,
                 diverge: float = 1e7, law=()):
        phases = list(ss) if isinstance(ss, (list, tuple)) else [ss]
        elements = list(elements)
        steady = [0.0] * len(elements) if steady is None else list(steady)
        self.items = [_Item(e, s) for e, s in zip(elements, steady)]
        self.held = Held(commands, limit, rate, law)
        self.commands = self.held.inputs                    # the held signals: commands, then the elements of the law
        hin = self.held.inputs
        self.phases = [_Phase(p, self.items, hin, levels) for p in phases]
        p0 = self.phases[0]
        self.levels, self.diverge = levels, float(diverge)
        self._hidden = set(self.held.outputs)
        self._demand = [p0.ss.outputs.index(n) for n in self.held.outputs]
        self._keep = [i for i, l in enumerate(p0.ss.outputs) if l not in self._hidden]
        self.inputs = [p0.ss.inputs[i] for i in p0.iu]
        self.outputs = [p0.ss.outputs[i] for i in self._keep] + [FORCE_PREFIX + it.name for it in self.items]
        self.states = list(p0.ss.states)
        self.A, self.B = p0.A, p0.Bu
        self.limit, self.rate = self.held.limit, self.held.rate
        self.smooth = [j for j, it in enumerate(self.items) if not it.pl or it.c2 > 0]
        self.info: dict = {}

    # ------------------------------------------------------------------ as a state space
    @property
    def n(self) -> int:
        return self.A.shape[0]

    def index(self, names, kind: str = "outputs"):
        lst = getattr(self, kind)
        return lst.index(names) if isinstance(names, str) else [lst.index(n) for n in names]

    def eig(self):
        """Roots with the nominal, the outer and the gap stiffness (with limited commands: controls held)."""
        return np.concatenate([np.linalg.eigvals(self.A)] + [np.linalg.eigvals(self.matrix(i)) for i in (0, 1)])

    def matrix(self, which: int):
        """State matrix with every element at its outer stiffness (0) or at the one inside its gap (1)."""
        ph = self.phases[0]
        return self.A - (ph.Bp * np.array([it.K_ends[which] - it.K_nom for it in self.items])) @ ph.c

    # ------------------------------------------------------------------ element state
    def start(self, x) -> tuple:
        y = self.phases[0].c @ x
        return (tuple(it.segment(v) for it, v in zip(self.items, y)), (0,) * len(self.items), tuple(float(v) for v in y))

    def forces(self, y, v, state):
        """Restoring force of every element beyond the trimmed one at the deflections ``y`` and rates ``v`` (without the
        viscous part, which the linear system contains)."""
        out = np.empty(len(self.items))
        for j, it in enumerate(self.items):
            if it.pl:
                _, _, s, m = it.seg[state[0][j]]
                out[j] = s * y[j] + m + it.rest(y[j], v[j])
            else:
                out[j] = it.K_nom * y[j] + it.rest(y[j], v[j])
            if it.Mf > 0:
                out[j] += it.kt * (y[j] - state[2][j]) if state[1][j] == 0 else state[1][j] * it.Mf
        return out

    def _correction(self, x, state, ph):
        y = ph.c @ x
        return -(self.forces(y, ph.v @ x, state) - np.array([it.K_nom for it in self.items]) * y)

    def _bounds(self, state):
        lo, hi = np.empty(len(self.items)), np.empty(len(self.items))
        for j, it in enumerate(self.items):
            a, b = it.seg[state[0][j]][:2]
            if it.Mf > 0 and state[1][j] == 0:
                a, b = max(a, state[2][j] - it.xy), min(b, state[2][j] + it.xy)
            lo[j], hi[j] = a - 1e-12 * it.scale, b + 1e-12 * it.scale
        return lo, hi

    def _changes(self, ph, state, x):
        """Element state after an instant found by :meth:`_step`."""
        y, v = ph.c @ x, ph.v @ x
        seg, mode, ys = (list(s) for s in state)
        for j, it in enumerate(self.items):
            if it.Mf > 0:
                if mode[j] == 0 and abs(y[j] - ys[j]) > it.xy:
                    mode[j] = 1 if y[j] > ys[j] else -1
                elif mode[j] != 0 and mode[j] * v[j] < 0:
                    ys[j], mode[j] = float(y[j] - mode[j] * it.xy), 0
            lo, hi = it.seg[seg[j]][:2]
            if y[j] > hi or y[j] < lo:
                seg[j] = it.segment(y[j])
        return tuple(seg), tuple(mode), tuple(ys)

    # ------------------------------------------------------------------ one step
    def _step(self, ph, x, state, u0, du, h, t0):
        """State and element state after ``h``; ``u0`` marched inputs at the start, ``du`` their rates."""
        L = self.levels
        total = 1 << L
        tick = h / total
        pos, nev = 0, 0
        slope = du
        while True:
            pr = ph.props(state, h)
            const = np.zeros(ph.B.shape[1])
            const[-len(self.items):] = ph.constant(state)
            lo, hi = self._bounds(state)
            slip = np.array(state[1], float)

            def go(l, xa, p, pr=pr, const=const):
                E, G1, G2 = pr[l]
                return xa + E @ xa + G1 @ (u0 + slope * (p * tick) + const) + G2 @ slope

            def leaves(xa, xb, tau, lo=lo, hi=hi, slip=slip):
                """An element leaves its linear range between two states."""
                yb = ph.c @ xb
                if np.any(yb > hi) or np.any(yb < lo) or not np.all(np.isfinite(yb)):
                    return True
                vb = ph.v @ xb
                if np.any(slip * vb < 0):
                    return True
                va = ph.v @ xa
                turn = va * vb < 0                                        # an extremum inside the step
                if np.any(turn):
                    ya = ph.c @ xa
                    for j in np.flatnonzero(turn):
                        reach = 0.5 * tau * max(abs(va[j]), abs(vb[j]))
                        if max(ya[j], yb[j]) + reach > hi[j] or min(ya[j], yb[j]) - reach < lo[j]:
                            z = _extremum(ya[j], va[j], yb[j], vb[j], tau)
                            if z > hi[j] or z < lo[j]:
                                return True
                return False
            # the whole rest of the step
            xe, p = x, pos
            for l in range(L, -1, -1):
                if (total - p) >> l & 1:
                    xn = go(l, xe, p)
                    if leaves(xe, xn, tick * (1 << l)):
                        break
                    xe, p = xn, p + (1 << l)
            else:
                return xe, state, nev
            # an element leaves its range within the piece of length 2^l that starts at p
            for m in range(l - 1, -1, -1):
                xn = go(m, xe, p)
                if not leaves(xe, xn, tick * (1 << m)):
                    xe, p = xn, p + (1 << m)
            x, pos = go(0, xe, p), p + 1
            if not np.all(np.isfinite(x)):
                raise ResponseDiverged(f"the response diverges at t = {t0:.4g} s", t0)
            state = self._changes(ph, state, x)
            nev += 1
            if nev > MAX_EVENTS:
                raise RuntimeError(f"time marching stalled at t = {t0 + pos * tick:.6g} s: {nev} changes of the nonlinear "
                                   "elements inside one step; use a shorter time step")
            if pos >= total:
                return x, state, nev

    def _held(self, ph, x, state, u1, lo, hi):
        """End values of the held inputs for the end state ``x``: limited commands, their demand and use, smooth laws."""
        ps = np.zeros(len(self.items))
        if self.smooth:
            y, v = ph.c @ x, ph.v @ x
            for j in self.smooth:
                ps[j] = -self.items[j].rest(y[j], v[j])
        if not self.commands:
            return np.zeros(0), ps, np.zeros(0), np.zeros(0, bool)
        r = self._demand
        free = ph.C[r] @ x + ph.Du[r] @ u1 + ph.Dp[r] @ self._correction(x, state, ph)
        w, dem, sat = self.held.solve(free, ph.Dw[r], lo, hi)
        return w, ps, dem, sat

    # ------------------------------------------------------------------ run
    def march(self, h, um, up, phase=None, x0=None, t0: float = 0.0) -> dict:
        """Steps ``h`` (nt - 1) with the inputs just before (``um``) and after (``up``) every sample.

        ``phase``: index of the system of each step.  Returns ``x``, ``y`` and ``y_left`` (after / before a jump of
        the inputs; the columns of ``outputs``), ``deflection``, ``force`` (nt, ne; total), ``events`` and with
        limited commands ``limits`` (as :meth:`flaap.transient.TransientAnalysis.run`)."""
        h, um, up = np.asarray(h, float), np.asarray(um, float), np.asarray(up, float)
        nt, ne, nc = h.size + 1, len(self.items), len(self.commands)
        phase = np.zeros(nt - 1, int) if phase is None else np.asarray(phase, int)
        x = np.zeros((nt, self.n))
        if x0 is not None:
            x[0] = x0
        state = self.start(x[0])
        states = [state]
        ph = self.phases[int(phase[0])]
        fast = ~np.isfinite(self.rate)
        Wm, Wp = np.zeros((nt, nc)), np.zeros((nt, nc))
        dem, sat = np.zeros((nt, nc)), np.zeros((nt, nc), bool)

        def right(k, w, ph):                                              # commands just after sample k
            lo, hi = np.where(fast, -self.limit, w), np.where(fast, self.limit, w)
            return self._held(ph, x[k], state, up[k], lo, hi)
        w0, p0, d, s = right(0, np.zeros(nc), ph)
        if nc:
            Wm[0] = Wp[0] = w0
            dem[0], sat[0] = d, s
        events, prev = 0, np.zeros(nc + ne)
        t = t0
        bound = np.array([self.diverge * it.scale + abs(it.d0) for it in self.items])
        held = bool(nc or self.smooth)
        quad = [j for j in self.smooth if self.items[j].c2 > 0]
        most = np.zeros(nc + ne)                                          # largest held values so far
        for k in range(nt - 1):
            ph, hk = self.phases[int(phase[k])], float(h[k])
            z0 = np.r_[w0, p0]
            z1 = z0 + prev * hk
            lo, hi = np.maximum(-self.limit, w0 - self.rate * hk), np.minimum(self.limit, w0 + self.rate * hk)
            z1[:nc] = np.clip(z1[:nc], lo, hi)
            u0 = np.r_[up[k], z0]
            for it in range(MAX_ITER):
                u1 = np.r_[um[k + 1], z1]
                xn, sn, nev = self._step(ph, x[k], state, u0, (u1 - u0) / hk, hk, t)
                if not held:
                    break
                w, p, d, s = self._held(ph, xn, sn, um[k + 1], lo, hi)
                new = np.r_[w, p]
                err = np.abs(new - z1)
                size = np.maximum(np.abs(new), np.r_[np.where(np.isfinite(self.limit), self.limit, 1e-3),
                                                     [max(abs(i.K_nom), i.e.K_ref) * i.scale for i in self.items]])
                if np.all(err <= 1e-10 * np.maximum(size, most)):
                    z1 = new
                    break
                if quad:                                                  # Newton step along the damper's own direction
                    G, v = ph.props(sn, hk)[-1][2], ph.v @ xn
                    for j in quad:
                        gain = float(ph.v[j] @ G[:, len(self.inputs) + nc + j]) / hk
                        new[nc + j] = z1[nc + j] + (new[nc + j] - z1[nc + j]) / (
                            1.0 + 2.0 * self.items[j].c2 * abs(v[j]) * max(gain, 0.0))
                z1 = new
            else:
                raise RuntimeError(f"the nonlinear elements or actuator limits do not converge at t = {t:.6g} s; use a "
                                   "shorter time step")
            events += nev
            most = np.maximum(most, np.abs(z1))
            x[k + 1], state = xn, sn
            t += hk
            y = ph.c @ xn
            if not np.all(np.abs(y) <= bound) or not np.all(np.isfinite(xn)):
                raise ResponseDiverged(f"the response diverges at t = {t:.4g} s", t)
            states.append(state)
            prev = (z1 - z0) / hk
            w0, p0 = z1[:nc], z1[nc:]
            if nc:
                Wm[k + 1] = w0
                dem[k + 1], sat[k + 1] = d, s
                nxt = self.phases[int(phase[min(k + 1, nt - 2)])]
                if nxt is not ph or np.any(um[k + 1] != up[k + 1]):
                    w0, _, d, s = right(k + 1, w0, nxt)
                    dem[k + 1] = np.where(np.abs(d) > np.abs(dem[k + 1]), d, dem[k + 1])
                    sat[k + 1] |= s & fast
                Wp[k + 1] = w0
        # outputs
        Y, Yv = x @ self.phases[0].c.T, x @ self.phases[0].v.T
        F = np.stack([self.forces(Y[k], Yv[k], states[k]) for k in range(nt)])
        P = -(F - Y * np.array([i.K_nom for i in self.items]))
        F = F + Yv * np.array([i.c for i in self.items])                 # the viscous part, for the report
        phr = np.r_[phase, phase[-1:]]
        phl = np.r_[phase[:1], phase]
        no = len(self.phases[0].ss.outputs)
        yr, yl = np.zeros((nt, no)), np.zeros((nt, no))
        for i, p in enumerate(self.phases):
            m = phr == i
            yr[m] = x[m] @ p.C.T + up[m] @ p.Du.T + P[m] @ p.Dp.T + Wp[m] @ p.Dw.T
            m = phl == i
            yl[m] = x[m] @ p.C.T + um[m] @ p.Du.T + P[m] @ p.Dp.T + Wm[m] @ p.Dw.T
        yl[0] = yr[0]
        d0, f0 = (np.array([getattr(i, a) for i in self.items]) for a in ("d0", "steady"))
        own = [self.phases[0].ss.outputs.index(PREFIX + i.name) for i in self.items]
        for a in (yr, yl):
            a[:, own] += d0
        out = {"x": x, "y": np.hstack([yr[:, self._keep], F + f0]), "y_left": np.hstack([yl[:, self._keep], F + f0]),
               "deflection": Y + d0, "force": F + f0, "events": events}
        if nc:
            share = np.r_[0.0, h] @ sat / np.sum(h)
            out["limits"] = {"demand": dem, "command": Wp, "saturated": sat, "time_share": share}
        self.info = {k: v for k, v in out.items() if k not in ("x", "y", "y_left")}
        return out

    def simulate(self, t, u, x0=None):
        """Response to the input samples ``u`` (nt, inputs) on a uniform grid: ``(y, x)`` as
        :meth:`flaap.timedomain.StateSpace.simulate`; more in ``info``."""
        t = np.asarray(t, float)
        u = np.asarray(u, float)
        u = u[:, None] if u.ndim == 1 else u
        dt = np.diff(t)
        if not np.allclose(dt, dt[0], rtol=1e-6, atol=1e-12):
            raise ValueError("simulate needs a uniform time grid")
        r = self.march(np.full(t.size - 1, dt[0]), u, u, x0=x0, t0=float(t[0]))
        return r["y"], r["x"]


def _extremum(y0, v0, y1, v1, h) -> float:
    """Largest departure from the ends of the cubic with these end values and rates (one turn inside)."""
    a = 2 * (y0 - y1) + h * (v0 + v1)
    b = 3 * (y1 - y0) - h * (2 * v0 + v1)
    c = h * v0
    if abs(a) < 1e-14 * (abs(b) + abs(c) + 1e-300):
        r = [-c / (2 * b)] if b else []
    else:
        q = b * b - 3 * a * c
        r = [] if q < 0 else [(-b + np.sqrt(q)) / (3 * a), (-b - np.sqrt(q)) / (3 * a)]
    val = [y0 + s * (c + s * (b + s * a)) for s in r if 0.0 < s < 1.0]
    if not val:
        return y1
    return max(val, key=lambda z: abs(z - 0.5 * (y0 + y1)))
