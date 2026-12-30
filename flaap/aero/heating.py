"""Aerodynamic heating of lifting surfaces and bodies in supersonic / hypersonic flow (engineering method).

The chain is the one of the usual engineering heating codes (streamlines + boundary layer on them):

1. **Outer flow.**  Lifting surfaces: shock-expansion along streamwise strips, in the plane normal to the leading
   edge when the edge is supersonic; a shock detached only in that plane (sharp, much swept edge) gives streamwise
   shock-expansion at the full Mach number, any other detached shock modified Newtonian pressure at the entropy of
   the normal shock.  Pointed bodies: tangent cone (Taylor-Maccoll) on the windward side, Prandtl-Meyer expansion of
   the free stream on the lee side.  Blunt bodies: modified Newtonian pressure; the entropy at the edge of the layer
   is the one behind the curved bow shock where the mass flow of the layer came through it (entropy swallowing).
2. **Streamlines** of a body: the free stream projected on the surface (Newtonian streamlines), traced from every
   point back to the stagnation point or the apex.  The distance ``h`` between neighbouring streamlines replaces the
   radius of a body of revolution (axisymmetric analogue), so cross flow at incidence thins the windward layer.
   On a lifting surface the streamlines are parallel to the free stream and h = 1.
3. **Boundary layer**: momentum thickness from an integral along the streamline, heating from the Reynolds analogy,
   compressibility through Eckert's reference enthalpy.  Laminar: Blasius friction (Zoby, Moss and Sutton).
   Turbulent: Karman-Schoenherr friction against the momentum thickness, Colburn's analogy.

Stagnation points use Fay and Riddell (dissociation left out), swept blunt leading edges the same relation for a
yawed cylinder.  The gas is calorically perfect air: above about 2000 K total temperature the real heating differs.
Not included: interaction of shocks and boundary layers, wing-body interference, separation; the edge entropy of a
lifting surface is the one of its leading-edge shock.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

GAMMA = 1.4
R_AIR = 287.05287
PR = 0.71
SIGMA = 5.670374419e-8          # W/(m^2 K^4)
MACH_MIN = 1.2                  # below this the outer-flow relations have no useful range


def viscosity(T):
    """Sutherland's law [Pa s]."""
    T = np.asarray(T, float)
    return 1.458e-6 * T ** 1.5 / (T + 110.4)


@dataclass
class Stream:
    """Free stream of a heating run."""

    mach: float
    p: float                    # Pa
    T: float                    # K
    gamma: float = GAMMA
    pr: float = PR

    def __post_init__(self):
        if self.mach < MACH_MIN:
            raise ValueError(f"aerodynamic heating needs a Mach number of at least {MACH_MIN:g} (got {self.mach:g})")
        g = self.gamma
        self.cp = g * R_AIR / (g - 1.0)
        self.rho = self.p / (R_AIR * self.T)
        self.a = math.sqrt(g * R_AIR * self.T)
        self.V = self.mach * self.a
        self.T0 = self.T * (1.0 + 0.5 * (g - 1.0) * self.mach ** 2)
        self.q = 0.5 * self.rho * self.V ** 2
        self.p02 = self.p * pitot_ratio(self.mach, g)
        self.reynolds = self.rho * self.V / float(viscosity(self.T))        # per metre


# ---------------------------------------------------------------- gas dynamics
def pitot_ratio(M, g=GAMMA):
    """Total pressure behind a normal shock over the static pressure ahead of it."""
    return ((g + 1) * M * M / 2) ** (g / (g - 1)) * ((g + 1) / (2 * g * M * M - (g - 1))) ** (1 / (g - 1))


def prandtl_meyer(M, g=GAMMA):
    M = np.maximum(np.asarray(M, float), 1.0)
    k = math.sqrt((g + 1) / (g - 1))
    b = np.sqrt(M * M - 1.0)
    return k * np.arctan(b / k) - np.arctan(b)


_PM_M = np.concatenate([1.0 + np.linspace(0.0, 1.0, 400) ** 2 * 4.0, np.geomspace(5.02, 400.0, 900)])


def inverse_prandtl_meyer(nu, g=GAMMA):
    return np.interp(np.clip(nu, 0.0, None), prandtl_meyer(_PM_M, g), _PM_M)


def _shock(Mn2, g):
    """Pressure and density ratio of a shock with the square ``Mn2`` of the normal Mach number."""
    return 1 + 2 * g / (g + 1) * (Mn2 - 1), (g + 1) * Mn2 / ((g - 1) * Mn2 + 2)


def _deflection(M, b, g):
    s2 = math.sin(b) ** 2
    return math.atan2(2 / math.tan(b) * (M * M * s2 - 1), M * M * (g + math.cos(2 * b)) + 2)


def oblique_shock(M, delta, g=GAMMA):
    """Weak attached shock for the deflection ``delta`` [rad]: (p2/p1, T2/T1, M2), or None when it is detached."""
    if delta <= 0.0:
        return 1.0, 1.0, M
    if M <= 1.0:
        return None
    lo = math.asin(1.0 / M)
    bs = np.linspace(lo, 0.5 * math.pi, 400)[1:-1]
    d = np.array([_deflection(M, b, g) for b in bs])
    i = int(np.argmax(d))
    if delta >= d[i]:
        return None
    hi = bs[i]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _deflection(M, mid, g) < delta:
            lo = mid
        else:
            hi = mid
    b = 0.5 * (lo + hi)
    pr, rr = _shock((M * math.sin(b)) ** 2, g)
    tr = pr / rr
    M2n2 = (1 + 0.5 * (g - 1) * (M * math.sin(b)) ** 2) / (g * (M * math.sin(b)) ** 2 - 0.5 * (g - 1))
    return pr, tr, math.sqrt(M2n2) / math.sin(b - delta)


def _cone_from_shock(M, b, g):
    """Taylor-Maccoll behind a conical shock of angle ``b``: (cone angle, p/p1, T/T1, Mach) at the surface."""
    d = _deflection(M, b, g)
    Mn1 = M * math.sin(b)
    pr, rr = _shock(Mn1 ** 2, g)
    M2 = math.sqrt((1 + 0.5 * (g - 1) * Mn1 ** 2) / (g * Mn1 ** 2 - 0.5 * (g - 1))) / math.sin(b - d)
    v = 1.0 / math.sqrt(2.0 / ((g - 1) * M2 * M2) + 1.0)       # velocity over its vacuum limit
    y = np.array([v * math.cos(b - d), -v * math.sin(b - d)])

    def f(t, y):
        vr, vt = y
        a = 0.5 * (g - 1) * (1 - vr * vr - vt * vt)
        return np.array([vt, (vt * vt * vr - a * (2 * vr + vt / math.tan(t))) / (a - vt * vt)])

    t, h = b, -b / 400.0
    while t + h > 1e-4:
        k1 = f(t, y)
        k2 = f(t + h / 2, y + h / 2 * k1)
        k3 = f(t + h / 2, y + h / 2 * k2)
        k4 = f(t + h, y + h * k3)
        yn = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if yn[1] >= 0.0:
            s = -y[1] / (yn[1] - y[1])
            y, t = y + s * (yn - y), t + s * h
            break
        y, t = yn, t + h
    v2 = float(y[0] ** 2)
    Mc = math.sqrt(2.0 / (g - 1) * v2 / (1 - v2))
    tr0 = (1 + 0.5 * (g - 1) * M * M) / (1 + 0.5 * (g - 1) * Mc * Mc)
    p2c = ((1 + 0.5 * (g - 1) * M2 * M2) / (1 + 0.5 * (g - 1) * Mc * Mc)) ** (g / (g - 1))
    return t, pr * p2c, tr0, Mc


def cone_table(M, g=GAMMA, n=90):
    """Surface state of circular cones at zero incidence: arrays (cone angle [rad], p/p1, T/T1, Mach, shock angle)
    from 0 up to the largest angle with an attached shock."""
    mu = math.asin(1.0 / M)
    rows = [(0.0, 1.0, 1.0, M, mu)]
    for b in mu + (0.5 * math.pi - mu) * np.linspace(0.0, 1.0, n + 2)[1:-1] ** 1.6:
        r = _cone_from_shock(M, float(b), g)
        if r[0] <= rows[-1][0]:
            if rows[-1][0] > 0.05:
                break
            continue
        rows.append(r + (float(b),))
    return np.array(rows).T


@dataclass
class Edge:
    """Boundary-layer edge state against the angle ``eta`` [rad] between the surface and the free stream."""

    eta: np.ndarray
    p: np.ndarray
    T: np.ndarray
    u: np.ndarray

    def at(self, eta):
        return tuple(np.interp(eta, self.eta, a) for a in (self.p, self.T, self.u))


def _speed(st: Stream, T):
    return np.sqrt(np.maximum(2.0 * st.cp * (st.T0 - T), 0.0))


def blunt_edge(st: Stream) -> Edge:
    """Modified Newtonian pressure, isentropic from the stagnation point behind the normal shock."""
    g = st.gamma
    eta = np.radians(np.linspace(-90.0, 90.0, 1441))
    p = np.where(eta > 0, st.p + (st.p02 - st.p) * np.sin(eta) ** 2, 0.0)
    nu = prandtl_meyer(st.mach, g) - eta
    M = inverse_prandtl_meyer(np.minimum(nu, prandtl_meyer(_PM_M[-1], g)), g)
    lee = st.p * ((1 + 0.5 * (g - 1) * st.mach ** 2) / (1 + 0.5 * (g - 1) * M * M)) ** (g / (g - 1))
    p = np.where(eta > 0, p, np.maximum(lee, 1e-3 * st.p))
    T = st.T0 * (p / st.p02) ** ((g - 1) / g)
    return Edge(eta, p, T, _speed(st, T))


def cone_edge(st: Stream) -> tuple[Edge, float]:
    """Tangent-cone edge state and the largest cone angle [rad] with an attached shock."""
    g = st.gamma
    th, pr, tr, *_ = cone_table(st.mach, g)
    lee = np.radians(np.linspace(-90.0, 0.0, 361))[:-1]
    M = inverse_prandtl_meyer(np.minimum(prandtl_meyer(st.mach, g) - lee, prandtl_meyer(_PM_M[-1], g)), g)
    tl = (1 + 0.5 * (g - 1) * st.mach ** 2) / (1 + 0.5 * (g - 1) * M * M)
    pl = np.maximum(tl ** (g / (g - 1)), 1e-3)
    tl = pl ** ((g - 1) / g)
    b = blunt_edge(st)
    hi = b.eta > th[-1] + 0.01                                 # steeper than any attached cone shock
    eta = np.concatenate([lee, th, b.eta[hi]])
    p = np.concatenate([pl, pr, b.p[hi] / st.p]) * st.p
    T = np.concatenate([tl, tr, b.T[hi] / st.T]) * st.T
    return Edge(eta, p, T, _speed(st, T)), float(th[-1])


def swallowed_edge(st: Stream, radius, p, eta, y):
    """Edge temperature and speed where the air came through the bow shock of a blunt nose at the distance ``y`` from
    the stagnation streamline: the pressure ``p`` at the entropy behind the shock there.

    Shock shape: the hyperbola of Billig (J. Spacecraft 4, 1967) for a sphere of ``radius``, its asymptote the shock
    of the tangent cone of the local surface angle ``eta``."""
    g, M = st.gamma, st.mach
    th, *_, bs = cone_table(M, g)
    Rc = radius * 1.143 * math.exp(0.54 / (M - 1.0) ** 1.2)
    a = y / Rc
    slope = np.sqrt(1.0 + (a * np.tan(np.interp(eta, th, bs))) ** 2) / np.maximum(a, 1e-9)     # tan of the shock angle
    Mn2 = np.maximum(M * M * slope ** 2 / (1.0 + slope ** 2), 1.0)
    pr, rr = _shock(Mn2, g)
    T = st.T * (pr / rr) * (p / (st.p * pr)) ** ((g - 1) / g)
    return T, _speed(st, T)


CORNER = math.radians(2.0)       # a larger step of the slope between two nodes is a corner (oblique shock when it compresses)


def strip_edge(st: Stream, slope, tan_sweep=0.0):
    """Edge state along one streamwise strip: ``slope`` (nodes,) angle of the surface to the free stream [rad],
    positive when it faces the flow.  Returns (p, T, u, step, shock): ``u`` the speed, ``step`` the length of the
    streamline per unit length of the strip, ``shock`` "" (attached), "blunt" (detached, modified Newtonian) or
    "swept" (detached only in the plane normal to the edge).

    In the last case the flow about the sharp edge is conical, not that of the infinite swept wing: streamwise
    shock-expansion at the full Mach number.  Its pressure is a little lower than that of the strongest attached
    shock of the normal plane, so it steps down there; the measured heating of delta wings follows it."""
    g = st.gamma
    slope = np.asarray(slope, float)
    cs = 1.0 / math.sqrt(1.0 + tan_sweep ** 2)
    if st.mach * cs < MACH_MIN:                                # subsonic edge: no shock in the plane normal to it
        cs = 1.0
    Mn = st.mach * cs
    th = np.arctan(np.tan(np.clip(slope, -1.5, 1.5)) / cs)
    numax = float(prandtl_meyer(_PM_M[-1], g))

    def step(u):
        un = np.sqrt(np.maximum(u * u - st.V ** 2 * (1 - cs * cs), 0.0))
        return cs * u / np.maximum(un, 1e-6 * st.V)

    shock = ""
    if th[0] > 0 and oblique_shock(Mn, float(th[0]), g) is None:
        if cs == 1.0 or oblique_shock(st.mach, float(slope[0]), g) is None:
            normal = Stream(Mn, st.p, st.T, g, st.pr)          # the speed along the edge is kept
            p, T, _ = blunt_edge(normal).at(th)
            u = _speed(st, T)
            return p, T, u, step(u), "blunt"
        cs, Mn, th, shock = 1.0, st.mach, np.clip(slope, -1.5, 1.5), "swept"
    cuts = [0] + [i for i in range(1, len(th)) if abs(th[i] - th[i - 1]) > CORNER] + [len(th)]
    p, T = np.empty_like(th), np.empty_like(th)
    M0, p0, T0, before = Mn, 1.0, 1.0, 0.0
    for i, j in zip(cuts[:-1], cuts[1:]):
        turn = float(th[i]) - before
        if turn > 0:
            sh = oblique_shock(M0, turn, g)
            if sh is None:                                      # detached: strong shock, flow just supersonic behind it
                pr, rr = _shock(M0 * M0, g)
                sh, shock = (pr, pr / rr, 1.0), shock or "blunt"
            M1, p1, T1 = sh[2], p0 * sh[0], T0 * sh[1]
            ref = float(th[i])
        else:
            M1, p1, T1, ref = M0, p0, T0, before
        M = inverse_prandtl_meyer(np.minimum(prandtl_meyer(M1, g) + ref - th[i:j], numax), g)
        t = (1 + 0.5 * (g - 1) * M1 ** 2) / (1 + 0.5 * (g - 1) * M * M)
        p[i:j] = p1 * t ** (g / (g - 1))
        T[i:j] = T1 * t
        M0, p0, T0, before = float(M[-1]), float(p[j - 1]), float(T[j - 1]), float(th[j - 1])
    p = np.maximum(p, 1e-3) * st.p
    T = T * st.T
    u = _speed(st, T)
    return p, T, u, step(u), shock


# ---------------------------------------------------------------- boundary layer
def _turbulent_friction(re_theta):
    """Half the incompressible local friction coefficient of Karman and Schoenherr against the momentum-thickness
    Reynolds number, as the power law c1 Re^-m that touches it: (m, c1)."""
    re = np.clip(re_theta, 100.0, 1e8)
    lg = np.log10(re)
    d = 17.08 * lg ** 2 + 25.11 * lg + 6.012
    m = (2 * 17.08 * lg + 25.11) / (d * math.log(10.0))
    return m, 0.5 / d * re ** m


def _reference(st: Stream, Te, ue, Tw, recovery):
    """Recovery enthalpy difference to the wall and the density / viscosity factors at Eckert's enthalpy."""
    Taw = Te + recovery * ue ** 2 / (2 * st.cp)
    Ts = 0.5 * (Te + Tw) + 0.22 * (Taw - Te)
    return Taw, Ts


def layer(st: Stream, s, p, T, u, h, Tw, transition=None, run=None, mass=False):
    """Heating at the last node of streamlines.

    ``s`` (nodes, points): distance from the origin; ``p, T, u``: edge state; ``h``: streamline spacing (any scale);
    ``Tw`` (points,): wall temperature, taken constant along the line; ``transition``: running-length Reynolds number
    of the edge state where the layer turns turbulent, None: laminar, 0: turbulent from the origin; ``run``: the
    running length of that Reynolds number when it is not ``s``; ``mass``: also return the mass flow of the layer per
    unit of ``h`` spacing at every node (velocity profiles: Blasius, 4.94 momentum thicknesses; 1/7 power, 9).

    Returns a dict of arrays (points,): q, h_c (film coefficient on the recovery temperature), Taw, q_laminar,
    q_turbulent (turbulent from the origin), Re_s, Re_theta, turbulent (bool)."""
    s, p, T, u, h = (np.asarray(a, float) for a in (s, p, T, u, h))
    Tw = np.broadcast_to(np.asarray(Tw, float), s.shape[1:])
    rho, mu = p / (R_AIR * T), viscosity(T)
    ds = np.diff(s, axis=0)

    def integral(f):
        return np.concatenate([np.zeros((1,) + s.shape[1:]), np.cumsum(0.5 * (f[1:] + f[:-1]) * ds, axis=0)])

    ue = np.maximum(u, 1e-9 * st.V)
    out = {}
    # laminar
    Taw, Ts = _reference(st, T, ue, Tw, math.sqrt(st.pr))
    rs, ms = p / (R_AIR * Ts), viscosity(Ts)
    I = integral(rs * ms * ue * h * h)
    thL = 0.664 * np.sqrt(np.maximum(I, 1e-300)) / (rho * ue * np.maximum(h, 1e-300))
    ReL = rho[-1] * ue[-1] * thL[-1] / mu[-1]
    hL = 0.22 / ReL * (rs[-1] / rho[-1]) * (ms[-1] / mu[-1]) * rho[-1] * ue[-1] * st.cp * st.pr ** -0.6
    qL = hL * (Taw[-1] - Tw)
    # turbulent: from the node ``i0`` on, starting with the laminar momentum thickness there
    TawT, TsT = _reference(st, T, ue, Tw, st.pr ** (1.0 / 3.0))
    rt, mt = p / (R_AIR * TsT), viscosity(TsT)
    Re_s = rho * ue * (s if run is None else run) / mu

    def turbulent(i0):
        n_nodes = s.shape[0]
        idx = np.arange(n_nodes).reshape((-1,) + (1,) * (s.ndim - 1))
        on = idx >= i0
        reth = np.full(s.shape[1:], 1000.0)                     # with the viscosity at the reference enthalpy
        take = np.clip(i0, 0, n_nodes - 1)[None]
        G0 = np.where(i0 > 0, np.take_along_axis(thL * rho * ue * h, take, 0)[0], 0.0)
        for _ in range(40):
            m, c1 = _turbulent_friction(reth)
            c3 = 1.0 + m
            It = integral(rt * ue * mt ** m * h ** c3 * on)
            Gs = (G0 ** c3 + c3 * c1 * It) ** (1.0 / c3)        # rho u theta h
            G = Gs[-1]
            new = np.maximum(G / (np.maximum(h[-1], 1e-300) * mt[-1]), 1e-6)
            done = np.max(np.abs(new / reth - 1.0)) < 1e-6
            reth = np.sqrt(reth * new) if not done else new
            if done:
                break
        m, c1 = _turbulent_friction(reth)
        return c1 * reth ** -m * rt[-1] * ue[-1] * st.cp * st.pr ** (-2.0 / 3.0), reth * mt[-1] / mu[-1], Gs

    zero = np.zeros(s.shape[1:], int)
    hT, reT, GT = turbulent(zero)
    qT = hT * (TawT[-1] - Tw)
    flow = 4.94 * thL * rho * ue * h
    if transition is None:
        tur = np.zeros(s.shape[1:], bool)
        hc, taw, reth = hL, Taw[-1], ReL
    elif transition <= 0:
        tur = hT > hL                       # next to a stagnation point the layer is too thin to be turbulent
        hc, taw, reth = np.where(tur, hT, hL), np.where(tur, TawT[-1], Taw[-1]), np.where(tur, reT, ReL)
        flow = np.maximum(flow, 9.0 * GT)
    else:
        hit = Re_s >= transition
        tur = hit[-1] | hit.any(axis=0)
        i0 = np.where(tur, np.argmax(hit, axis=0), s.shape[0] - 1)
        hX, reX, GX = turbulent(i0)
        flow = np.where(hit | (np.cumsum(hit, axis=0) > 0), np.maximum(flow, 9.0 * GX), flow)
        hc = np.where(tur, np.maximum(hX, hL), hL)
        taw = np.where(tur, TawT[-1], Taw[-1])
        reth = np.where(tur, reX, ReL)
    out.update(q=hc * (taw - Tw), h_c=hc, Taw=taw, q_laminar=qL, q_turbulent=qT, Re_s=Re_s[-1], Re_theta=reth,
               turbulent=tur, p=p[-1], Te=T[-1], ue=ue[-1], Tw=np.array(Tw))
    if mass:
        out["mass"] = flow
    return out


def radiation_wall(solve, Taw, emissivity, ambient=0.0, tol=0.01):
    """Wall temperature where the heating ``solve(Tw)['q']`` equals the radiated heat (bisection, per point)."""
    lo, hi = np.full(np.shape(Taw), 20.0), np.array(Taw, float)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        up = solve(mid)["q"] > emissivity * SIGMA * (mid ** 4 - ambient ** 4)
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        if np.max(hi - lo) < tol:
            break
    return 0.5 * (lo + hi)


def stagnation_point(st: Stream, radius: float, Tw, normal_mach_sweep: float = 0.0, cylinder: bool = False):
    """Fay-Riddell heating [W/m^2] at the stagnation point of a sphere of ``radius`` or, with ``cylinder``, on the
    stagnation line of a cylinder yawed by ``normal_mach_sweep`` [rad].  Returns (q, film coefficient, Taw)."""
    g = st.gamma
    cs = math.cos(normal_mach_sweep)
    Mn = st.mach * cs
    if Mn <= 1.0:
        p0n = st.p * (1 + 0.5 * (g - 1) * Mn * Mn) ** (g / (g - 1))
    else:
        p0n = st.p * pitot_ratio(Mn, g)
    vt = st.V * math.sin(normal_mach_sweep)
    Te = st.T0 - vt * vt / (2 * st.cp)                          # flow along the edge keeps the tangential speed
    Taw = Te + math.sqrt(st.pr) * vt * vt / (2 * st.cp)
    rho_e, mu_e = p0n / (R_AIR * Te), float(viscosity(Te))
    Tw = np.asarray(Tw, float)
    rho_w, mu_w = p0n / (R_AIR * Tw), viscosity(Tw)
    K = math.sqrt(2.0 * max(p0n - st.p, 0.0) / rho_e) / radius
    c = 0.57 if cylinder else 0.763
    hc = c * st.pr ** -0.6 * (rho_e * mu_e) ** 0.4 * (rho_w * mu_w) ** 0.1 * math.sqrt(K) * st.cp
    return hc * (Taw - Tw), hc, Taw


# ---------------------------------------------------------------- bodies
@dataclass
class BodySurface:
    """Surface of one body on a grid of rings (first index, nose -> tail) and azimuth (0: bottom, counted towards +y).

    ``s``: mean length along the meridians; ``P``, ``N``: points and outward unit normals (rings, azimuth, 3);
    ``Ps``, ``Pf``: derivatives of the points with s and with the azimuth, the latter divided by s."""

    name: str
    s: np.ndarray
    P: np.ndarray
    N: np.ndarray
    Ps: np.ndarray
    Pf: np.ndarray
    nose_angle: float           # [rad] angle of the surface to the axis at the nose
    nose_radius: float          # [m], 0 for a pointed nose


def body_surface(name, x, yc, zc, ry, rz, n_phi=72, ring=None) -> BodySurface:
    """Surface of elliptic sections (centres ``yc, zc``, half-axes ``ry, rz``) at the stations ``x``; ``ring``:
    (stations, n_phi, 2) y, z of general sections instead (azimuth 0 at the bottom, counted towards +y).

    Generators are straight between the stations.  Where they turn by less than 15 deg the stations are taken as
    samples of a smooth shape (one normal), otherwise as a corner.  A flat front face becomes a flat cap of a sphere of
    3.3 times its radius, which has about its velocity gradient at the stagnation point."""
    x = np.asarray(x, float)
    ph = 2 * np.pi * np.arange(n_phi) / n_phi
    if ring is None:
        Y = np.asarray(yc)[:, None] + np.asarray(ry)[:, None] * np.sin(ph)
        Z = np.asarray(zc)[:, None] - np.asarray(rz)[:, None] * np.cos(ph)
    else:
        Y, Z = ring[..., 0], ring[..., 1]
    P = np.stack([np.repeat(x[:, None], n_phi, 1), Y, Z], -1)
    size = np.linalg.norm(P - P.mean(1, keepdims=True), axis=-1).max(1)
    flat = size[0] > 1e-6 * max(size.max(), 1e-12)
    if flat:
        f = np.sin(np.linspace(0.0, 1.0, 9)[:-1] * math.asin(1 / 3.3)) * 3.3
        c = P[0].mean(0)
        cap = c + f[:, None, None] * (P[0] - c)[None]
        Rb = np.linalg.norm(P[0] - c, axis=-1).mean()
        cap[..., 0] = x[0] - Rb * (np.sqrt(3.3 ** 2 - f ** 2) - math.sqrt(3.3 ** 2 - 1.0))[:, None]
        P = np.concatenate([cap, P])
    seg = np.diff(P, axis=0)
    ls = np.linalg.norm(seg, axis=-1).mean(1)
    keep = ls > 1e-9 * max(float(np.ptp(P[..., 0])), 1e-12)
    P = np.concatenate([P[:1], P[1:][keep]])
    seg = np.diff(P, axis=0)
    ls = np.linalg.norm(seg, axis=-1).mean(1)
    s = np.concatenate([[0.0], np.cumsum(ls)])
    dP = (np.roll(P, -1, 1) - np.roll(P, 1, 1)) / (2 * math.sin(2 * np.pi / n_phi))     # d/d azimuth, exact on circles
    # two rings per segment (its ends), so that a corner keeps the normals of both sides
    S, PP, PS, PF = [], [], [], []
    for i in range(len(ls)):
        for w in (1e-7, 1 - 1e-7):
            S.append(s[i] + w * ls[i])
            PP.append(P[i] + w * seg[i])
            PS.append(seg[i] / ls[i])
            PF.append((dP[i] + w * (dP[i + 1] - dP[i])) / S[-1])
    S, PP, PS, PF = np.array(S), np.array(PP), np.array(PS), np.array(PF)
    N = np.cross(PF, PS)
    N /= np.maximum(np.linalg.norm(N, axis=-1, keepdims=True), 1e-300)
    k = int(np.argmax(size)) if not flat else 1
    k = min(2 * max(k, 1), len(N) - 1)
    if np.sum(N[k] * (PP[k] - PP[k].mean(0))) < 0:
        N = -N

    def unit(a):
        return a / np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1e-300)

    first = N[0].mean(0)
    round_nose = -first[0] > math.sin(math.radians(75.0))
    for i in range(1, len(ls)):
        if np.mean((N[2 * i - 1] * N[2 * i]).sum(-1)) > math.cos(math.radians(15.0)):
            N[2 * i - 1] = N[2 * i] = unit(N[2 * i - 1] + N[2 * i])
            PS[2 * i - 1] = PS[2 * i] = 0.5 * (PS[2 * i - 1] + PS[2 * i])
    R = 0.0
    if round_nose:                                              # the normal at the pole is the axis
        N[0] = np.array([-1.0, 0.0, 0.0])
        PS[0] = unit(PS[0] * np.array([0.0, 1.0, 1.0]))
        eta = np.arcsin(np.clip(-N[..., 0].mean(1), -1, 1))
        low = np.nonzero(eta < math.radians(65.0))[0]
        j = int(low[0]) if len(low) else len(S) - 1
        if j > 1 and eta[j] < eta[j - 1] - math.radians(10.0):   # the corner of a flat cap
            j -= 1
        R = float(S[j] / max(0.5 * math.pi - eta[j], 1e-6))
    ang = 0.5 * math.pi if round_nose else math.asin(float(np.clip(-first[0], -1, 1)))
    return BodySurface(name, S, PP, N, PS, PF, ang, R)


class _Field:
    """Interpolation of ring data: linear in s, cubic and periodic in the azimuth."""

    def __init__(self, b: BodySurface):
        self.s, self.nf = b.s, b.P.shape[1]
        self.D = np.concatenate([b.N, b.Ps, b.Pf], -1)

    def __call__(self, s, phi):
        i = np.clip(np.searchsorted(self.s, s) - 1, 0, len(self.s) - 2)
        w = np.clip((s - self.s[i]) / (self.s[i + 1] - self.s[i]), 0.0, 1.0)[:, None]
        f = np.mod(phi, 2 * np.pi) * self.nf / (2 * np.pi)
        j = np.floor(f).astype(int)
        t = (f - j)[:, None]
        c = (0.5 * (-t + 2 * t ** 2 - t ** 3), 0.5 * (2 - 5 * t ** 2 + 3 * t ** 3),
             0.5 * (t + 4 * t ** 2 - 3 * t ** 3), 0.5 * (-t ** 2 + t ** 3))
        d = 0.0
        for k in range(4):
            jj = (j + k - 1) % self.nf
            d = d + c[k] * ((1 - w) * self.D[i, jj] + w * self.D[i + 1, jj])
        return d[:, :3], d[:, 3:6], d[:, 6:9]


def _flow_direction(F: _Field, a, b, V):
    """Streamline direction in the chart (a, b) = s (cos, sin)(azimuth), unit speed on the surface, with the sine of
    the angle to the free stream and the chart vectors on the surface."""
    s = np.maximum(np.hypot(a, b), 1e-14)
    ph = np.arctan2(b, a)
    n, Ps, Pf = F(s, ph)
    n = n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
    ca, sa = (a / s)[:, None], (b / s)[:, None]
    Pa, Pb = Ps * ca - Pf * sa, Ps * sa + Pf * ca
    vn = n @ V
    t = V[None] - vn[:, None] * n
    t = t / np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-12)
    E, G, H = (Pa * Pa).sum(1), (Pb * Pb).sum(1), (Pa * Pb).sum(1)
    ta, tb = (t * Pa).sum(1), (t * Pb).sum(1)
    det = np.maximum(E * G - H * H, 1e-300)
    return (ta * G - tb * H) / det, (tb * E - ta * H) / det, -vn, t, n, Pa, Pb


def trace_back(body: BodySurface, s, phi, alpha: float, steps: int = 420, rate: float = 0.04):
    """Streamlines of the free stream at the incidence ``alpha`` [rad] through the points (s, azimuth), followed
    back to their origin.  Returns (distance from the origin, spacing h relative to the point, angle of the surface to
    the free stream), each (nodes, points) from the origin to the point."""
    F = _Field(body)
    V = np.array([math.cos(alpha), 0.0, math.sin(alpha)])
    a0 = 0.0
    if body.nose_radius > 0.0:                                  # stagnation point on the windward meridian
        g = np.linspace(-0.2, 0.9, 4000) * min(body.s[-1], 3.0 * body.nose_radius + 1e-12)
        sg = np.where(np.abs(g) < 1e-12, 1e-12, g)
        _, _, sn, *_ = _flow_direction(F, sg, np.zeros_like(sg), V)
        a0 = float(sg[int(np.argmax(sn))]) if alpha else 0.0
    a, b = np.asarray(s) * np.cos(phi), np.asarray(s) * np.sin(phi)
    da, db, sn, t, n, Pa, Pb = _flow_direction(F, a, b, V)
    e = np.cross(n, t)                                          # neighbour streamline: a small step across the flow
    d0 = 1e-4 * np.hypot(a - a0, b)
    E, G, H = (Pa * Pa).sum(1), (Pb * Pb).sum(1), (Pa * Pb).sum(1)
    ea, eb = (e * Pa).sum(1), (e * Pb).sum(1)
    det = np.maximum(E * G - H * H, 1e-300)
    a2, b2 = a + d0 * (ea * G - eb * H) / det, b + d0 * (eb * E - ea * H) / det
    dist, hh, sins = [np.zeros_like(a)], [np.ones_like(a)], [sn]
    L = np.zeros_like(a)
    for _ in range(steps):
        dl = rate * np.maximum(np.hypot(a - a0, b), 1e-12)
        new = []
        for (x, y) in ((a, b), (a2, b2)):
            u, v, *_ = _flow_direction(F, x, y, V)
            u2, v2, *_ = _flow_direction(F, x - 0.5 * dl * u, y - 0.5 * dl * v, V)
            new.append((x - dl * u2, y - dl * v2))
        (a, b), (a2, b2) = new
        L = L + dl
        _, _, sn, t, n, Pa, Pb = _flow_direction(F, a, b, V)
        sep = Pa * (a2 - a)[:, None] + Pb * (b2 - b)[:, None]
        h = np.abs((sep * np.cross(n, t)).sum(1)) / d0
        dist.append(L)
        hh.append(np.maximum(h, 1e-12))
        sins.append(sn)
    dist = np.array(dist)
    return (dist[-1] - dist)[::-1], np.array(hh)[::-1], np.arcsin(np.clip(np.array(sins)[::-1], -1, 1))


@dataclass
class HeatingResult:
    """Heating on one part (surface side or body)."""

    name: str
    side: str                   # upper | lower | body
    xyz: np.ndarray             # (n, 3)
    data: dict                  # arrays (n,) of :func:`layer`, with Tw and the film coefficient
    shape: tuple                # grid shape of the points: (span strips, chord) or (stations, azimuth)
    notes: list = field(default_factory=list)


def _finish(st, hist, wall, emissivity, transition, run=None, nose=None):
    """Solve one set of streamlines at the wall temperature ``wall`` (None: radiation equilibrium).  ``nose`` (radius,
    surface angle at the nodes): the edge entropy follows from the mass flow of the layer (:func:`swallowed_edge`)."""
    def solve(Tw):
        return layer(st, *hist, Tw, transition, run)

    Tw = np.full(hist[0].shape[1], 300.0 if wall is None else float(wall))
    if nose is not None:
        s, p, T, u, h = hist
        near = np.where((s >= 0.05 * nose[0]).any(axis=0), np.argmax(s >= 0.05 * nose[0], axis=0), len(s) - 1)[None]
        spread = (np.take_along_axis(h, near, 0) / np.take_along_axis(s, near, 0))[0]    # there h = s x angle
        for it in range(40):
            if wall is None and it % 4 == 0:
                Tw = radiation_wall(solve, solve(Tw)["Taw"], emissivity, tol=0.5)
            flow = layer(st, *hist, Tw, transition, run, mass=True)["mass"] / spread
            Tn, un = swallowed_edge(st, nose[0], p, nose[1], np.sqrt(2.0 * flow / (st.rho * st.V)))
            change = float(np.max(np.abs(Tn / hist[2] - 1.0)))
            hist = (s, p, 0.5 * (hist[2] + Tn), 0.5 * (hist[3] + un), h)
            if change < 1e-3:
                break
    if wall is None:
        Tw = radiation_wall(solve, solve(Tw)["Taw"], emissivity)
    return solve(Tw)


def body_heating(st: Stream, body: BodySurface, alpha: float, wall=300.0, emissivity=0.8, transition=None,
                 n_axial: int = 30, n_circ: int = 12) -> HeatingResult:
    """Heating on a body at the incidence ``alpha`` [rad] on ``n_axial`` stations x ``n_circ`` + 1 azimuth angles from the
    windward to the lee meridian (the other half is the mirror image); ``wall`` [K], None: radiation equilibrium."""
    edge, attached = cone_edge(st)
    notes = []
    sharp = body.nose_radius == 0.0 and body.nose_angle + abs(alpha) < attached
    if not sharp:
        edge = blunt_edge(st)
    L = body.s[-1]
    s0 = max(0.02 * L, 1e-6) if sharp else min(0.1 * body.nose_radius if body.nose_radius else 0.01 * L, 0.02 * L)
    s = s0 + (L * (1 - 1e-6) - s0) * np.linspace(0, 1, n_axial) ** (1.0 if sharp else 1.6)
    phi = np.linspace(0.0, np.pi, n_circ + 1)
    Sg, Fg = (g.ravel() for g in np.meshgrid(s, phi, indexing="ij"))
    # off the symmetry plane by a hair: the lee and windward lines themselves are streamlines
    dist, h, eta = trace_back(body, Sg, Fg, alpha)
    p, T, u = edge.at(eta)
    r = _finish(st, (dist, p, T, u, h), wall, emissivity, transition,
                nose=(body.nose_radius, eta) if not sharp and body.nose_radius > 0.0 else None)
    r["angle"] = eta[-1]
    i = np.clip(np.searchsorted(body.s, Sg) - 1, 0, len(body.s) - 2)
    w = ((Sg - body.s[i]) / (body.s[i + 1] - body.s[i]))[:, None]
    f = Fg * body.P.shape[1] / (2 * np.pi)
    j = np.floor(f).astype(int)
    q = (f - j)[:, None]
    nf = body.P.shape[1]
    xyz = ((1 - w) * ((1 - q) * body.P[i, j % nf] + q * body.P[i, (j + 1) % nf])
           + w * ((1 - q) * body.P[i + 1, j % nf] + q * body.P[i + 1, (j + 1) % nf]))
    if np.any(eta[-1] < -0.01):
        notes.append("the lee side is separated in a real flow at this incidence; its heating is only a rough figure")
    return HeatingResult(body.name, "body", xyz, r, (n_axial, n_circ + 1), notes)


# ---------------------------------------------------------------- lifting surfaces
def strip_heating(st: Stream, chord, xi, slope_of, tan_sweep=0.0, wall=300.0, emissivity=0.8, transition=None,
                  nodes: int = 160):
    """Heating at the chord fractions ``xi`` of a streamwise strip; ``slope_of(xi)``: angle of the surface to the free
    stream [rad], positive facing the flow.  Returns (dict of :func:`layer`, shock of :func:`strip_edge`).

    The strip belongs to an infinite swept wing: neighbouring streamlines are copies of each other shifted along the
    span, so their spacing is un / u and a step ds normal to the edge takes the length ds u / un.  At a round swept
    edge (un -> 0) this gives the finite heating of the attachment line."""
    x = np.linspace(0.0, 1.0, 1201) ** 2
    slope = slope_of(np.maximum(x, 1e-6))
    p, T, u, ratio, shock = strip_edge(st, slope, tan_sweep)
    ds = 1.0 / np.cos(np.clip(slope, -1.5, 1.5))
    s = np.concatenate([[0.0], np.cumsum(0.5 * (ds[1:] + ds[:-1]) * np.diff(x))])      # length along the surface
    xi = np.asarray(xi, float)
    g = np.concatenate([[0.0], np.geomspace(1e-5, 1.0, nodes - 1)])[:, None] * np.interp(xi, x, s)[None]
    p, T, u, ratio = (np.interp(g, s, a) for a in (p, T, u, ratio))
    dl = 0.5 * (ratio[1:] + ratio[:-1]) * np.diff(g, axis=0) * chord
    length = np.concatenate([np.zeros((1,) + xi.shape), np.cumsum(dl, axis=0)])
    r = _finish(st, (length, p, T, u, 1.0 / ratio), wall, emissivity, transition, g * chord)
    r["angle"] = slope_of(xi)
    return r, shock
