"""Unsteady slender-body theory for bodies (config ``body_method slender``), next to the DLM wing boxes.

The body is not a closed potential-flow surface here (zona6: source panels, which give the d'Alembert closure:
no net lift of a closed body, the lift of a pointed nose is cancelled by a negative load on the aft end) but a
slender body in the sense of Munk and of Bisplinghoff, Ashley & Halfman (Aeroelasticity, ch. 5-6).  The force
per length on a body whose axis moves with the lateral displacement ``h(x, t)`` is::

    f(x) = -rho D/Dt [ m(x) Dh/Dt ],   D/Dt = d/dt + U d/dx,   m = rho S_c   (apparent mass per length)

with ``S_z = pi r_y^2`` for a vertical motion and ``S_y = pi r_z^2`` for a lateral one (half-axes ``r_y``,
``r_z`` of an elliptic section, equal for a circle).  A section given by points has the apparent mass of its contour
(:mod:`flaap.aero.cross_flow`: a 2x2 tensor; ``S_yz`` of a section turned about the body axis gives a side force in a
vertical motion).  With ``exp(i w t)``, ``W = h' + i (k/b) h`` (the same normalwash
FLAAP uses everywhere) and ``q = rho U^2 / 2`` this is::

    f / q = -2 (i k/b + d/dx) [ S W ]

A steady incidence gives ``f = rho U^2 alpha S'(x)``: the lift sits where the section grows, a cylinder carries
none, a pointed nose with a cylinder behind it has ``C_N,alpha = 2`` per base area (Munk).  The slender-body force
has no Mach number correction.  Nothing of the wake of the body is modelled: the force of the section area that
ends at the base is not recovered (the body is open behind, as in the classical formula).

Discretisation: the axial stations of the body (the section table / ring stations of the panel body) with the
section area ``S`` exact at the stations; the modal normalwash ``W`` at the stations is the mean of the
adjacent strips (a strip = a ring of the body panels; the modes are the displacement ``d`` and slope ``dx`` of
the panel centroids, averaged over the ring).  The force of a strip between stations ``i`` and ``i + 1`` is::

    F_s / q = -2 [ i (k/b) (SW_i + SW_{i+1})/2 dx_s + SW_{i+1} - SW_i ],     SW_i = S_i W_i

(the first strip starts from ``SW = 0``, so a blunt nose has its slender-body nose force).  The strip force is
handed to the body panels of the ring as a pressure ``Cp_p = -(n_p . G)`` with ``G = M^+ F``, ``M = sum_p A_p n_p
n_p^T``, which reproduces the strip force exactly and has no axial component for a cylinder; so everything that
uses ``body_cp`` of the zona6 model (generalized forces by the panel displacement, nodal loads, station loads)
works unchanged.

Wing-body interference is NOT modelled in the sense of slender-body interference factors: the wing boxes (DLM)
do not see the body (no body upwash, no body shielding of the wing) and the body does not see the wing, except
for two things kept from the zona6 model: (1) wing boxes inside the body (``interior``, ``body_carry auto``)
keep the circulation of the exposed wing across the body (Helmholtz), and (2) the load of these carry-through
boxes is applied to the body strip it lies in (the lift carried over to the body; ``body_carry_load no`` drops it).
Left out: the force and moment of a rolling body whose section is not round, the body upwash on the wing (adding the cross-flow upwash ``W r^2 / y^2`` of the body doublet on top of
the carry-through boxes double counts the carry-over), the wing downwash on the body, the body's effect on the wing
unsteady wake, and the Nastran interference elements.
"""
from __future__ import annotations

import numpy as np

from .cross_flow import section_tensors
from .dlm import still_plane_boxes
from .zona6 import BodyModes, BodyPanels, Zona6Model


def _strips(bp: BodyPanels) -> dict:
    """Strip geometry of every body: stations (xs), section areas, panel -> strip map, pseudo-inverse of M."""
    if not bp.sections or any(s is None for s in bp.sections):
        raise ValueError("body_method slender needs the axial sections of the bodies (bodies built from the "
                         "bodyN / body_sectionsN rows or body_auto)")
    cap = bp.is_cap
    ring = np.asarray(bp.ring, int)
    strip_of = np.full(bp.n, -1, int)
    rows = []                                   # one entry per strip
    k0 = 0
    for b, sec in enumerate(bp.sections):
        xs = np.asarray(sec["xs"], float)
        ns = xs.size - 1
        pb = (bp.body_id == b) & ~cap
        if ns < 1:
            raise ValueError(f"body {bp.names[b]}: a slender body needs at least two stations")
        if pb.any() and int(ring[pb].max()) >= ns:
            raise ValueError(f"body {bp.names[b]}: ring index beyond the stations")
        strip_of[pb] = k0 + ring[pb]
        for i in range(ns):
            idx = np.where(pb & (ring == i))[0]
            M = (bp.area[idx, None, None] * bp.normal[idx, :, None] * bp.normal[idx, None, :]).sum(axis=0) \
                if idx.size else np.zeros((3, 3))
            rows.append(dict(body=b, i=i, panels=idx, Minv=np.linalg.pinv(M, rcond=1e-9) if idx.size else M,
                             x0=xs[i], x1=xs[i + 1]))
        k0 += ns
    return {"strip_of": strip_of, "rows": rows, "nstrip": k0}


class SlenderZona6Model(Zona6Model):
    """Wing (DLM) + slender-body theory body; API of :class:`Zona6Model` (same ``solve`` / ``table`` results).

    ``carry_load``: the load of the carry-through boxes (``interior``) goes onto the body strip it lies in (default);
    False drops it (the circulation of the exposed wing still continues through the body)."""

    def __init__(self, mesh, modes, bodies: BodyPanels, body_modes: BodyModes, mach: float, bref: float,
                 x_gust0: float | None = None, interior: np.ndarray | None = None,
                 carry_load: bool = True):
        super().__init__(mesh, modes, bodies, body_modes, mach, bref, x_gust0=x_gust0, interior=interior)
        self.carry_load = bool(carry_load)
        self._st = _strips(bodies)
        self._dcache: dict = {}
        self._setup_bodies(bodies)
        # strip of every interior wing box (its load goes to the body)
        self._box_strip = None
        if mesh is not None and self.interior.any():
            self._box_strip = self._assign_boxes(np.where(self.interior)[0])

    def _setup_bodies(self, bp: BodyPanels):
        """Stations, force directions and load factor of every body.  On a half model a body on the plane y = 0 is a
        half body (half the force, only the direction the symmetry leaves free); a body off the plane is a whole one."""
        half = bp.symmetry in ("symmetric", "antisymmetric")
        # stations of each body: x, apparent mass per length and density (S_y, S_z, S_yz), y, z of the axis, mean radius
        self._sta = []
        for b, sec in enumerate(bp.sections):
            xs = np.asarray(sec["xs"], float)
            ry, rz = np.asarray(sec["ry"], float), np.asarray(sec["rz"], float)
            T = section_tensors(sec)
            self._sta.append(dict(x=xs, Sz=T[:, 1, 1], Sy=T[:, 0, 0], Syz=T[:, 0, 1],
                                  yc=np.asarray(sec["yc"], float), zc=np.asarray(sec["zc"], float),
                                  r=np.sqrt(0.5 * (ry ** 2 + rz ** 2))))
        self._centre = [bool(half and np.abs(s["yc"]).max() <= 1e-6 * max(np.ptp(s["x"]), 1e-300)) for s in self._sta]
        self._comps = [((2,) if bp.symmetry == "symmetric" else (1,)) if c else (1, 2) for c in self._centre]
        self._facs = [0.5 if c else 1.0 for c in self._centre]
        self._comp = tuple(sorted(set().union(*self._comps)))

    # ---------------------------------------------------------------- helpers
    def _strip_index(self, body: int) -> int:
        return sum(len(s["x"]) - 1 for s in self._sta[:body])

    def _assign_boxes(self, boxes: np.ndarray) -> np.ndarray:
        fp = self.mesh.force_point[boxes]
        out = np.zeros(len(boxes), int)
        for n, p in enumerate(fp):
            best, bd = (0, 0), np.inf
            for b, s in enumerate(self._sta):
                x = float(np.clip(p[0], s["x"][0], s["x"][-1]))
                dist = np.hypot(p[1] - np.interp(x, s["x"], s["yc"]), p[2] - np.interp(x, s["x"], s["zc"]))
                dist += abs(p[0] - x)
                i = int(np.clip(np.searchsorted(s["x"], x, side="right") - 1, 0, len(s["x"]) - 2))
                if dist < bd:
                    best, bd = (b, i), dist
            out[n] = self._strip_index(best[0]) + best[1]
        return out

    def _ring_means(self, d: np.ndarray) -> np.ndarray:
        """Area-weighted ring mean (nstrip, 3, nm) of a panel quantity d (Nb, 3, nm)."""
        bp = self.bodies
        out = np.zeros((self._st["nstrip"],) + d.shape[1:], d.dtype)
        for s, row in enumerate(self._st["rows"]):
            idx = row["panels"]
            if idx.size:
                w = bp.area[idx] / bp.area[idx].sum()
                out[s] = np.tensordot(w, d[idx], axes=(0, 0))
        return out

    def _stations(self, strip_vals: np.ndarray) -> list:
        """Strip values (nstrip, ...) -> per body station values (ns + 1, ...): mean of the two strips at a station."""
        out, k0 = [], 0
        for s in self._sta:
            ns = len(s["x"]) - 1
            v = strip_vals[k0:k0 + ns]
            st = np.concatenate([v[:1], 0.5 * (v[:-1] + v[1:]), v[-1:]], axis=0)
            out.append(st)
            k0 += ns
        return out

    def _strip_forces(self, wu: float, W: list, which: int, area: str | None = None) -> np.ndarray:
        """Strip forces per q (nstrip, ncol) in direction ``which`` (1 = y, 2 = z) from the station normalwash W
        (list per body of (ns + 1, ncol)), with the half factor of a body on the plane of a half model.
        ``area``: the entry of the apparent mass (default: the one along ``which``)."""
        out = []
        for b, s in enumerate(self._sta):
            S = s[area or ("Sz" if which == 2 else "Sy")][:, None]
            SW = S * W[b]
            lo = np.vstack([np.zeros((1, SW.shape[1]), SW.dtype), SW[1:-1]])     # strip 0 starts from SW = 0
            hi = SW[1:]
            dxs = np.diff(s["x"])[:, None]
            mid = 0.5 * (SW[:-1] + SW[1:])
            fac = self._facs[b] if which in self._comps[b] else 0.0
            out.append(-2.0 * fac * (1j * wu * mid * dxs + hi - lo))
        return np.concatenate(out, axis=0)

    def _cross_forces(self, wu: float, W: dict, F: np.ndarray):
        """Adds to the strip forces ``F`` the force across the motion of sections turned about the body axis (S_yz);
        ``W``: :meth:`_body_w`."""
        for b, s in enumerate(self._sta):
            if len(self._comps[b]) == 2 and np.abs(s["Syz"]).max() > 1e-6 * max(s["Sz"].max(), s["Sy"].max()):
                k0 = self._strip_index(b)
                sl = slice(k0, k0 + len(s["x"]) - 1)
                for c in (1, 2):
                    F[sl, c] += self._strip_forces(wu, W[3 - c], c, "Syz")[sl]

    # ---------------------------------------------------------------- wing
    def _dww(self, k: float) -> np.ndarray:
        key = round(float(k) / self.bref, 14)
        if key in self._dcache:
            return self._dcache[key]
        mesh = self.mesh
        D = np.array(self.dlm.aic(k, self.bref), complex)
        for i, donors in self.carry.items():
            D[i] = 0.0
            D[i, i] = mesh.chord[i]
            for j, wt in donors:
                D[i, j] -= wt * mesh.chord[j]
        self._dcache[key] = D
        return D

    def _body_w(self, wu: float, gust: bool):
        """Per body: station normalwash per component, columns = modes (+ gust)."""
        bm = self.bm
        Dm = self._ring_means(bm.d)
        DXm = self._ring_means(bm.dx)
        res = {}
        for c in self._comp:
            Wc = DXm[:, c, :] + 1j * wu * Dm[:, c, :]                     # (nstrip, nm)
            cols = self._stations(Wc)
            if gust:
                g = [(-np.exp(-1j * wu * (s["x"] - self.x_gust0)) if c == 2 else np.zeros(len(s["x"])))[:, None]
                     for s in self._sta]
                cols = [np.hstack([a, gg]) for a, gg in zip(cols, g)]
            res[c] = cols
        return res

    def wing_operator(self, k: float) -> np.ndarray:
        """The slender bodies put no wash on the wing: the matrix of the wing alone, with the carry-through boxes."""
        return self._dww(k)

    # ---------------------------------------------------------------- solution
    def _solve(self, k: float, gust: bool):
        wu = float(k) / self.bref
        nm = self.bm.d.shape[2]
        Wst = self._body_w(wu, gust)
        dcp = np.zeros((0, nm + (1 if gust else 0)), complex)
        if self.mesh is not None:
            Ww = self.modes.hx_c + 1j * wu * self.modes.h_c
            if gust:
                Ww = np.hstack([Ww, self.gust_normalwash(k)[:self.nw, None]])
            Ww = np.array(Ww, complex)
            Ww[self.interior] = 0.0
            Ww = still_plane_boxes(Ww, self.mesh)
            D = self._dww(k)
            if self.correction is None:
                dcp = np.linalg.solve(D, Ww)
            else:
                dcp = self._carry_pressures(D, self.correction.solve(D, Ww, k, self.modes.names))
        ncol = nm + (1 if gust else 0)
        F = np.zeros((self._st["nstrip"], 3, ncol), complex)         # strip forces per q (y, z)
        for c in self._comp:
            F[:, c, :] = self._strip_forces(wu, Wst[c], c)
        self._cross_forces(wu, Wst, F)
        if self._box_strip is not None and self.carry_load:              # load of the carry-through boxes
            ib = np.where(self.interior)[0]
            fb = (dcp[ib] * (self.mesh.area[ib])[:, None])[:, None, :] * self.mesh.normal[ib][:, :, None]
            np.add.at(F, self._box_strip, fb)
        if self.inlet is not None:
            F += self.inlet.forces(k, gust)
        return dcp, self._panel_pressure(F), F

    def _panel_pressure(self, F: np.ndarray) -> np.ndarray:
        """Pressure of the body panels (Nb, ncol) with the strip resultants ``F`` (nstrip, 3, ncol)."""
        bp = self.bodies
        G = np.empty_like(F)
        for s, row in enumerate(self._st["rows"]):
            G[s] = row["Minv"] @ F[s]
        so = self._st["strip_of"]
        cpb = np.zeros((bp.n, F.shape[2]), complex)
        on = so >= 0
        cpb[on] = -np.einsum("pk,pkc->pc", bp.normal[on], G[so[on]])
        return cpb

    def solve_pressures(self, k, rhs):
        raise NotImplementedError("the slender-body model takes the mode motion, not a normalwash: use solve / table")

    def solve(self, k: float, gust: bool = True):
        dcp, cpb, F = self._solve(k, gust)
        # generalized force of the body: virtual work of the strip forces over the axis displacement of the modes
        # (not of the panel pressure: its axial components cancel in the resultant but not in the work of an
        # axial displacement that varies around the section)
        Dm = self._ring_means(self.bm.d)
        Q = np.einsum("skm,skc->mc", Dm, F)
        if self.mesh is not None:
            HA = self.modes.h_f * (self.mesh.area * ~self.interior)[:, None]
            Q = Q + HA.T @ dcp
        if gust:
            return Q[:, :-1], Q[:, -1], dcp[:, :-1], dcp[:, -1], cpb
        return Q, None, dcp, None, cpb
