"""Static aeroelasticity: trim, divergence, control effectiveness / reversal.

Uses the steady (k = 0) generalized aerodynamic forces of a set of
"variables" ``xi`` that are columns of the GAF matrix: structural modes
(elastic and rigid-body, ``ns`` of them, first) followed by trim
parameters (``alpha``, ``pitch_rate``, ``roll_rate``, control surfaces,
...).  The steady equations (one per structural mode) are::

    K eta - q Q0[s, :] xi = -M a                     (a: rigid accelerations)

where the acceleration vector ``a`` contains gravity + inertia, e.g. for
a symmetric maneuver with plunge mode ``h = 1`` and load factor
``n_z``: ``a_plunge = n_z g`` (gravity is the uniform field ``-g`` along the
plunge mode).  For free-free elastic modes the right-hand side vanishes
on the elastic rows (inertia relief is automatic); for clamped
("fixed-root") elastic modes coupled with rigid modes through a full
mass matrix it does not.

Each variable is either *free* (solved for) or *fixed* (given);
the number of free variables must equal the number of equations
(``ns``).  This is the Nastran SOL 144 formulation in modal coordinates.

:meth:`StaticAeroelastic.solve` is that square solve.  The general trim
:meth:`StaticAeroelastic.trim` takes any subset of rigid-body equations
(Fz, My, Mx, Mz, Fy - the rigid modes present), prescribed variables,
load factors / angular accelerations, and free variables; with redundant
free variables (controls) it returns the minimum weighted deflection
inside the control limits.  :meth:`StaticAeroelastic.derivatives` gives
the rigid, flexible-restrained and flexible-unrestrained stability and
control derivatives (:func:`coefficient_rows` supplies the coefficient
rows C_L, C_Y, C_m, C_l, C_n).

Also provided:

* :func:`divergence` - lowest positive dynamic pressure with
  ``det(K - q Q0_ee) = 0``,
* :func:`control_effectiveness` - flexible-to-rigid ratio of a control
  derivative (aileron effectiveness), and :func:`reversal` (zero
  effectiveness dynamic pressure).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq

from .errors import InputError

G0 = 9.80665
# prefix of a trim_free entry that names the acceleration of a rigid-body mode as an unknown ("accel:roll")
ACCEL = "accel:"

# rigid-body structural mode -> the equilibrium equation it supplies (general trim)
RIGID_EQUATIONS = {"surge": "Fx", "lateral": "Fy", "sway": "Fy", "plunge": "Fz",
                   "roll": "Mx", "pitch": "My", "yaw": "Mz"}
# aerodynamic trim parameters (not controls): weight 0 in the minimum-deflection objective
STATE_VARIABLES = ("alpha", "beta", "roll_rate", "pitch_rate", "yaw_rate")
# trim parameters a symmetry condition admits, and the aerodynamic coefficients it produces
STATES_BY_SYMMETRY = {"none": STATE_VARIABLES, "symmetric": ("alpha", "pitch_rate"),
                      "antisymmetric": ("beta", "roll_rate", "yaw_rate")}
COEFFICIENTS_BY_SYMMETRY = {"none": ("CL", "Cm", "CY", "Cl", "Cn"), "symmetric": ("CL", "Cm"),
                            "antisymmetric": ("CY", "Cl", "Cn")}
# name of the jig-shape normalwash column (twist / incidence / camber; Nastran W2GJ) when it is carried as a
# GAF column (:func:`jig_mode`); :meth:`StaticAeroelastic.trim` / ``derivatives`` take it as ``w0``
JIG = "jig"


class TrimError(ValueError):
    """The trim problem as posed has no (unique) solution; the message names the variable / equation."""


@dataclass
class TrimResult:
    q: float
    names: list[str]
    xi: np.ndarray                     # all variables
    cp: np.ndarray | None = None       # box dCp (steady)
    loads: dict = field(default_factory=dict)
    forces: np.ndarray | None = None   # generalized aero forces q Q0 xi (structural rows)

    def __getitem__(self, name):
        return float(self.xi[self.names.index(name)])

    def summary(self) -> str:
        lines = [f"Static aeroelastic trim, q = {self.q:.6g} Pa"]
        for n, v in zip(self.names, self.xi):
            lines.append(f"  {n:>16s} = {v: .6e}")
        for k, v in self.loads.items():
            lines.append(f"  {k:>16s} = {v: .6e}")
        return "\n".join(lines)


@dataclass
class GeneralTrimResult(TrimResult):
    """Result of :meth:`StaticAeroelastic.trim` (a :class:`TrimResult` plus what was solved)."""
    equations: list = field(default_factory=list)      # equations solved ('Fz', 'My', ...)
    dropped: list = field(default_factory=list)        # equations satisfied identically (nothing acts on them)
    free: list = field(default_factory=list)           # free trim variables
    kind: str = "determined"                           # 'determined' | 'minimum' (redundant free variables)
    active: dict = field(default_factory=dict)         # {variable: 'lower' | 'upper'} limits that are active
    multipliers: dict = field(default_factory=dict)    # KKT multipliers (>= 0) of the active limits
    objective: float = 0.0                             # sum w u^2 + sum w_L L^2 of the minimum solution
    weights: dict = field(default_factory=dict)        # weights used ({variable: w})
    R: np.ndarray | None = None                        # reduced trim equations R u = r (elastic modes condensed)
    r: np.ndarray | None = None
    accel: dict = field(default_factory=dict)
    residual: float = 0.0                              # |K eta - q Q xi + M a| / max(|M a|, |q Q xi|)
    external: dict = field(default_factory=dict)       # {external force name: magnitude} (applied / solved forces)
    constraint_values: dict = field(default_factory=dict)   # {constrained load: value}
    quadratic_value: float | None = None               # value of the ``quadratic`` term (drag coefficient)

    def __getitem__(self, name):
        return float(self.external[name]) if name in self.external else super().__getitem__(name)

    def describe(self) -> str:
        """One line saying what was solved, e.g. ``3 equations (Fz, My, Mx), 4 free variables: ...``."""
        ne, nf = len(self.equations), len(self.free)
        s = f"{ne} equation{'s' if ne != 1 else ''} ({', '.join(self.equations) or 'none'}), " \
            f"{nf} free variable{'s' if nf != 1 else ''} ({', '.join(self.free) or 'none'}): "
        if self.kind == "determined":
            s += "determined trim"
        else:
            s += "minimum-deflection solution (weighted least squares)" if self.quadratic_value is None \
                else "minimum-drag solution"
            s += "".join(f", {n} at {side} limit" for n, side in self.active.items()) if self.active \
                else ", no limit active"
        if self.dropped:
            s += f"; {', '.join(self.dropped)} satisfied identically (no load, no free variable acts)"
        return s


@dataclass
class Derivatives:
    """Stability / control derivatives at one dynamic pressure (:meth:`StaticAeroelastic.derivatives`).

    The arrays are ``(len(coefficients), len(variables))``; ``inertial`` is
    ``(len(coefficients), len(rigid_modes))``: restrained derivative with respect to a rigid acceleration.
    ``intercept`` ``{form: (len(coefficients),)}`` holds the coefficients at zero trim variables produced by a
    jig-shape normalwash ``w0`` (C_L0, C_m0, ...; empty without ``w0``)."""
    q: float
    variables: list
    coefficients: list
    rigid: np.ndarray
    restrained: np.ndarray
    unrestrained: np.ndarray
    inertial: np.ndarray
    rigid_modes: list = field(default_factory=list)
    intercept: dict = field(default_factory=dict)

    def value(self, form: str, coef: str, var: str) -> float:
        """``form``: 'rigid' | 'restrained' | 'unrestrained' | 'inertial' (then ``var`` is a rigid mode)."""
        cols = self.rigid_modes if form == "inertial" else self.variables
        return float(getattr(self, form)[self.coefficients.index(coef), cols.index(var)])

    def zero(self, form: str, coef: str) -> float:
        """Intercept (coefficient at zero trim variables, from the jig shape ``w0``); 0 without ``w0``."""
        if form not in self.intercept:
            return 0.0
        return float(self.intercept[form][self.coefficients.index(coef)])

    def ratio(self, form: str = "restrained") -> np.ndarray:
        """Flexible / rigid ratio (nan where the rigid derivative is zero)."""
        flex = getattr(self, form)
        tiny = 1e-12 * max(float(np.abs(self.rigid).max()) if self.rigid.size else 0.0, 1e-300)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(np.abs(self.rigid) > tiny, flex / self.rigid, np.nan)


class StaticAeroelastic:
    """Steady aeroelastic model.

    Parameters
    ----------
    M, K : (ns, ns) generalized mass / stiffness of the structural modes
    Q0   : (ns, nv) steady GAF rows of the structural modes for all
           variables (``nv >= ns``; structural modes first)
    names : variable names (``nv``)
    cp0  : optional (N, nv) steady box pressures per unit variable
    load_rows : optional dict ``label -> (nv,)`` aero load rows per unit q
    inertia_rows : optional dict ``label -> (ns,)`` mapping rigid/elastic
           accelerations ``a`` to station loads (``-T M_fe Phi``)
    rigid : names of the rigid-body structural modes (general trim, derivatives);
           default: the structural modes named as in ``RIGID_EQUATIONS``
    aero : optional steady aerodynamic operator (the :class:`~flaap.aero.gaf.AeroModel` the GAF table was
           computed with); only needed to pass a jig-shape normalwash ``w0`` as a per-box column
    load_ops : optional dict ``label -> (N,)`` station load per unit q per box dCp
           (:func:`load_operators`); with ``aero``, it puts the ``w0`` pressure into the station loads
    """

    def __init__(self, M, K, Q0, names, cp0=None, load_rows=None, inertia_rows=None,
                 stiffness_rows=None, rigid=None, aero=None, load_ops=None):
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        self.Q0 = np.real(np.asarray(Q0))
        self.names = list(names)
        self.ns = self.M.shape[0]
        self.nv = self.Q0.shape[1]
        if len(self.names) != self.nv:
            raise ValueError("names must label every GAF column")
        self.cp0 = None if cp0 is None else np.real(np.asarray(cp0))
        self.load_rows = load_rows or {}
        self.inertia_rows = inertia_rows or {}
        self.stiffness_rows = stiffness_rows or {}
        self.rigid_names = [n for n in self.names[:self.ns] if n in RIGID_EQUATIONS] if rigid is None \
            else list(rigid)
        self.aero = aero
        self.load_ops = load_ops or {}

    @classmethod
    def from_table(cls, M, K, table, **kw):
        i0 = int(np.argmin(np.abs(table.k)))
        if abs(table.k[i0]) > 1e-9:
            raise ValueError("GAF table needs k = 0 for static aeroelasticity")
        ns = np.atleast_2d(M).shape[0]
        cp0 = None if table.cp is None else table.cp[i0]
        return cls(M, K, table.Q[i0][:ns], table.names, cp0=cp0, **kw)

    def index(self, name) -> int:
        return self.names.index(name)

    # ------------------------------------------------------------------
    def solve(self, q: float, fixed: dict | None = None, free=None, accel: dict | None = None,
              stations=True) -> TrimResult:
        """Solve the trim equations.

        ``fixed``: ``{name: value}`` for prescribed variables (others
        default to 0 unless listed in ``free``).  ``free``: names of the
        unknown trim variables; all structural modes that are not fixed are
        free automatically.  ``accel``: ``{mode name: acceleration}`` (e.g.
        ``{'plunge': nz * g}``).
        """
        fixed = dict(fixed or {})
        free = list(free or [])
        unknown = [n for n in self.names[:self.ns] if n not in fixed] + \
                  [n for n in free if n not in self.names[:self.ns]]
        if len(unknown) != self.ns:
            raise ValueError(f"{len(unknown)} unknowns {unknown} for {self.ns} equations")
        a = np.zeros(self.ns)
        for n, v in (accel or {}).items():
            a[self.index(n)] = v
        Kfull = np.zeros((self.ns, self.nv))
        Kfull[:, :self.ns] = self.K
        Afull = Kfull - q * self.Q0                 # residual = Afull xi + M a = 0
        iu = [self.index(n) for n in unknown]
        xf = np.zeros(self.nv)
        for n, v in fixed.items():
            xf[self.index(n)] = v
        rhs = -self.M @ a - Afull @ xf
        sol = np.linalg.solve(Afull[:, iu], rhs)
        xi = xf.copy()
        xi[iu] = sol
        res = TrimResult(q, self.names, xi)
        res.forces = q * self.Q0 @ xi
        if self.cp0 is not None:
            res.cp = self.cp0 @ xi
        if stations:
            for lab, row in self.load_rows.items():
                v = q * np.real(row) @ xi
                if lab in self.inertia_rows:
                    v += self.inertia_rows[lab] @ a
                res.loads[lab] = float(v)
            for lab, row in self.stiffness_rows.items():
                res.loads[lab + ".mdm"] = float(row @ xi[:self.ns])
        return res

    # ------------------------------------------------------------------
    def elastic_subset(self, elastic):
        idx = [self.index(n) if isinstance(n, str) else int(n) for n in elastic]
        return idx

    def divergence(self, elastic=None) -> float | None:
        """Divergence dynamic pressure of the (clamped / fixed-trim) system."""
        idx = list(range(self.ns)) if elastic is None else self.elastic_subset(elastic)
        return divergence(self.K[np.ix_(idx, idx)], self.Q0[np.ix_(idx, idx)])

    def effectiveness(self, q, control: str, row, elastic=None, rigid_vars=()):
        """Ratio of flexible to rigid derivative of output ``row`` (nv,) w.r.t.
        ``control``, with the variables in ``rigid_vars`` held at zero and
        all structural modes in ``elastic`` free."""
        idx = list(range(self.ns)) if elastic is None else self.elastic_subset(elastic)
        return control_effectiveness(self.K[np.ix_(idx, idx)], self.Q0[np.ix_(idx, idx)],
                                     self.Q0[idx, self.index(control)], np.real(row)[idx],
                                     float(np.real(row)[self.index(control)]), q)

    # ------------------------------------------------------------------ general trim
    def _split(self):
        """Indices of the rigid-body modes (they supply the trim equations) and of the elastic modes."""
        ir = [self.index(n) for n in self.rigid_names]
        ie = [i for i in range(self.ns) if i not in ir]
        return ir, ie

    def equations(self) -> list:
        """Names of the rigid-body equilibrium equations (Fz, My, Mx, Mz, Fy, ...) of this model."""
        return [RIGID_EQUATIONS.get(n, n) for n in self.rigid_names]

    def _tfull(self, C) -> np.ndarray:
        T = np.eye(self.nv)
        ir, ie = self._split()
        if ir and ie:
            T[np.ix_(ir, ie)] = -np.asarray(C, float).reshape(len(ir), len(ie))
        return T

    def transformed(self, C) -> "StaticAeroelastic":
        """The same aircraft in other body axes: elastic shapes ``phi_e' = phi_e - Phi_r C``.

        ``C`` (n_rigid, n_elastic) is the rigid-body motion that is taken out of every elastic shape, so
        ``eta = T eta'`` with ``T = [[I, -C], [0, I]]`` and ``M' = T^T M T``, ``Q0' = T^T Q0 T`` (aero rows and
        columns, pressures and station rows alike).  With ``C`` = motion of the reference point in the elastic
        shapes the new elastic coordinates are *restrained at the reference point* (:func:`reference_attachment`);
        with ``C = M_rr^-1 M_re`` they are the *mean axes* (:meth:`mean_axes`)."""
        T = self._tfull(C)
        Ts = T[:self.ns, :self.ns]
        return StaticAeroelastic(Ts.T @ self.M @ Ts, Ts.T @ self.K @ Ts, Ts.T @ self.Q0 @ T, self.names,
                                 cp0=None if self.cp0 is None else self.cp0 @ T,
                                 load_rows={k: np.real(r) @ T for k, r in self.load_rows.items()},
                                 inertia_rows={k: r @ Ts for k, r in self.inertia_rows.items()},
                                 stiffness_rows={k: r @ Ts for k, r in self.stiffness_rows.items()},
                                 rigid=self.rigid_names)

    def mean_axes_matrix(self) -> np.ndarray:
        """``C = M_rr^-1 M_re``: the transformation of :meth:`transformed` to mean axes (``M_re' = 0``)."""
        ir, ie = self._split()
        if not ir or not ie:
            return np.zeros((len(ir), len(ie)))
        return np.linalg.solve(self.M[np.ix_(ir, ir)], self.M[np.ix_(ir, ie)])

    def mean_axes(self) -> "StaticAeroelastic":
        """The model in mean axes: the elastic shapes carry no linear / angular momentum of the rigid modes."""
        return self.transformed(self.mean_axes_matrix())

    def jig_terms(self, w0) -> dict | None:
        """Steady aerodynamic terms (per unit q) of a jig-shape normalwash ``w0``.

        ``w0`` is the initial normalwash w/U of the undeformed, untrimmed aircraft (twist, incidence, camber:
        the analogue of Nastran W2GJ), one value per box in exactly the convention of the ``alpha`` column of
        :func:`~flaap.aero.gaf.rigid_aero_modes` (``w0 = a0 * hx_alpha`` is a uniform incidence ``a0`` [rad],
        nose up; for a planar box ``w0 = -slope`` of the jig camber line).  It enters the steady equations as
        a constant column fixed at 1::

            K eta - q Q0 xi - q Q_w = -M a,       Q_w = H_f^T diag(A) dCp_w,    dCp_w = D(0)^-1 w0

        Accepted forms: ``None`` (no jig term); a per-box column (N,), converted with ``aero`` (the
        :class:`~flaap.aero.gaf.AeroModel` the table was built with) and ``load_ops`` for the station loads; or
        the precomputed terms ``{'Q': (ns,), 'cp': (N,) or None, 'loads': {label: value}, 'rows':
        {coefficient: value}}`` (e.g. the ``jig`` column of a GAF table computed with :func:`jig_mode`, for any
        aerodynamic method).  Returns that dict (``loads`` covers every label of ``load_rows``)."""
        if w0 is None:
            return None
        if isinstance(w0, dict):
            J = {"Q": np.real(np.asarray(w0["Q"], float)).reshape(self.ns),
                 "cp": None if w0.get("cp") is None else np.real(np.asarray(w0["cp"])).ravel(),
                 "loads": {k: float(x) for k, x in (w0.get("loads") or {}).items()},
                 "rows": {k: float(x) for k, x in (w0.get("rows") or {}).items()}}
        else:
            w = np.real(np.asarray(w0, float)).ravel()
            if self.aero is None:
                raise ValueError("w0 as a per-box normalwash column needs the steady aerodynamic operator: "
                                 "StaticAeroelastic.from_table(..., aero=<the AeroModel of the table>), or pass "
                                 "the precomputed terms {'Q': ..., 'cp': ..., 'loads': ...}")
            mesh = self.aero.mesh
            if w.size != mesh.n:
                raise ValueError(f"w0 has {w.size} values for {mesh.n} aerodynamic boxes")
            hf = np.real(np.asarray(self.aero.modes.h_f))[:, :self.ns]
            corr = getattr(self.aero, "correction", None)       # the built-in shape goes with the angle of attack
            plain = corr is not None and corr.columns is not None and "jig" not in corr.columns
            cp = np.real(np.linalg.solve(self.aero.computed_aic(0.0) if plain else self.aero.aic(0.0), w.astype(complex)))
            loads = {}
            for lab, op in self.load_ops.items():
                loads[lab] = float(np.real(np.asarray(op)) @ cp)
            J = {"Q": (hf * mesh.area[:, None]).T @ cp, "cp": cp, "loads": loads, "rows": {}}
        missing = [lab for lab in self.load_rows if lab not in J["loads"]]
        if missing:
            raise ValueError(f"w0: no jig-shape load for the station(s) {', '.join(missing)}; pass load_ops="
                             f"load_operators(mesh, stations) to StaticAeroelastic (or 'loads' in the w0 terms)")
        return J

    def trim(self, q: float, free, fixed: dict | None = None, accel: dict | None = None,
             weights: dict | None = None, limits: dict | None = None, load_weights: dict | None = None,
             stations=True, w0=None, external: dict | None = None, links: dict | None = None,
             constraints: dict | None = None, quadratic=None) -> "GeneralTrimResult":
        """General static trim: any set of rigid-body equations, prescribed and free variables.

        The rigid-body modes of the model (``rigid_names``: plunge -> Fz, pitch -> My, roll -> Mx,
        yaw -> Mz, lateral / sway -> Fy) supply the equations; the elastic modes are always free and are
        condensed out, which leaves ``R u = r`` for the ``free`` variables ``u`` (trim parameters such as
        ``alpha``, ``beta``, the rates, controls - or a rigid displacement such as ``pitch``).  Everything
        that is neither free nor in ``fixed`` is zero, including the rigid displacements, which do not enter
        the statics (plunge / sway position, bank angle).  ``accel``: ``{rigid mode: acceleration}`` (load
        factors and angular accelerations, e.g. ``{'plunge': n_z g, 'roll': pdot}``).

        * as many free variables as equations: the *determined* trim (``kind = 'determined'``);
        * more free variables (redundant controls): the *minimum* solution (``kind = 'minimum'``) of ::

              min  sum_i w_i u_i^2 + sum_L w_L L(u)^2     subject to   R u = r,   lo <= u <= hi

          with ``weights`` (default 1 for a control, 0 for ``alpha``, ``beta``, the rates and rigid
          displacements), ``load_weights`` ``{station label: w_L}`` (a monitor-station load of ``load_rows``,
          e.g. wing-root bending) and ``limits`` ``{name: (lo, hi)}``.  Without active limits this is the
          closed-form equality-constrained least-squares solution in the null space of ``R``; otherwise
          the active set is found with SLSQP and the solution is recomputed exactly on it
          (``active`` lists the variables on a limit, ``multipliers`` their KKT multipliers >= 0);
        * fewer free variables, a free variable that loads no equation, dependent equations, or no solution
          inside the limits raise :class:`TrimError` with the variable / equation named.

        An equation on which neither a free variable nor the right-hand side acts (e.g. the roll equation
        in a purely symmetric problem) is satisfied identically and is left out (``dropped``).

        ``w0``: jig-shape normalwash (twist / incidence / camber, :meth:`jig_terms`); a constant term in every
        force / moment balance and in the elastic equations, included in ``cp``, ``forces`` and the station
        loads.  ``w0 = None`` and a zero ``w0`` give identical results.

        ``external``: applied forces that are not aerodynamic (thrust, tow, rocket, ground test loads), ``{name:
        (gen (ns,), {station label: load})}`` per unit magnitude: ``gen = Phi(node)^T F``.  A name in ``fixed`` acts
        with that magnitude, a name in ``free`` is solved for (thrust as a trim variable); not listed: 0.  The
        magnitudes are returned in ``external`` (Nastran AEFORCE / AEPARM, ZAERO thrust in TRIM).

        ``links``: ``{dependent: (independent, slope)}`` or ``{dependent: [(independent, slope), ...]}``: the variable
        ``dependent`` is ``fixed value + sum slope x independent`` (one linear piece of a control schedule, Nastran
        CSSCHD; a linked trim variable, ZAERO TRIMLNK).

        ``constraints``: ``{load label: (lo, hi)}`` keeps loads of ``load_rows`` / ``external`` (station loads, hinge
        moments) inside bounds, with the same active-set solution as ``limits`` (ZAERO TRIMCON); the values are in
        ``constraint_values``.  Determined trims raise :class:`TrimError` when one is violated.

        ``quadratic``: another quadratic term of the minimum solution, such as the drag coefficient
        (:func:`flaap.trim_objective.drag_form`): a callable that receives ``E`` (nv + 1, nf + 1), the trim variables
        (rows; the last row is the constant 1 of the jig shape) per free variable and for the constant (last column),
        and returns the symmetric matrix ``B`` of the term ``[u, 1] B [u, 1]'``.  Its value at the solution is in
        ``quadratic_value``."""
        from scipy.optimize import linprog, minimize
        fixed = dict(fixed or {})
        external, links = dict(external or {}), dict(links or {})
        clash = [n for n in external if n in self.names]
        if clash:
            raise TrimError(f"external force(s) {', '.join(clash)} carry the name of a trim variable")
        vnames = self.names + list(external)
        nv, nt = self.nv, self.nv + len(external)
        free = list(free or [])
        afree = [n for n in free if str(n).startswith(ACCEL)]       # free accelerations (last)
        free = [n for n in free if n not in afree] + afree
        acc_modes = [n[len(ACCEL):] for n in afree]
        for n in [n for n in free if n not in afree] + list(fixed) + list(accel or {}) + list(weights or {})                 + list(limits or {}):
            if n not in vnames:
                raise TrimError(f"unknown trim variable {n!r}; variables: {', '.join(vnames)}")
        for m in acc_modes:
            if m not in self.rigid_names:
                raise TrimError(f"free acceleration of {m!r}: not a rigid-body mode of this model "
                                f"({', '.join(self.rigid_names) or 'none'})")
            if m in (accel or {}):
                raise TrimError(f"the acceleration of {m} is both prescribed (accel) and free")
        both = [n for n in free if n in fixed]
        if both or len(set(free)) != len(free):
            raise TrimError(f"trim variable(s) {', '.join(both or free)} listed twice (free and fixed, or repeated)")
        ir, ie_all = self._split()
        ie = [i for i in ie_all if self.names[i] not in fixed]
        jf = [vnames.index(n) for n in free if n not in afree]
        if any(j in ie for j in jf):
            raise TrimError("elastic modes are always free in a trim; do not list them in free")
        a = np.zeros(self.ns)
        for n, val in (accel or {}).items():
            a[self.index(n)] = val
        Kfull = np.zeros((self.ns, self.nv))
        Kfull[:, :self.ns] = self.K
        A = Kfull - q * self.Q0                              # residual = A xi + M a = 0
        if external:                                          # applied forces: columns -gen of unit magnitude
            gen = np.column_stack([np.asarray(external[n][0], float).reshape(self.ns) for n in external])
            A = np.hstack([A, -gen])
        T = np.eye(nt)                                        # xi = T x: scheduled controls follow their variable
        for dep, pairs in links.items():
            for ind, slope in ([pairs] if isinstance(pairs, tuple) else pairs):
                for n in (dep, ind):
                    if n not in vnames:
                        raise TrimError(f"schedule: unknown trim variable {n!r}; variables: {', '.join(vnames)}")
                if dep in free or ind in links:
                    raise TrimError(f"schedule of {dep}: {dep} is free, or {ind} itself follows a schedule or link")
                T[vnames.index(dep), vnames.index(ind)] += float(slope)
        A0, A = A, A @ T

        def load_row(lab):
            """Row of one load over ``x`` (per unit variable, dynamic pressure included)."""
            if lab not in self.load_rows and not any(lab in external[n][1] for n in external):
                raise TrimError(f"load {lab!r} is not a monitor-station load of this trim; "
                                f"available: {', '.join(self.load_rows) or 'none'}")
            aero = q * np.real(np.asarray(self.load_rows.get(lab, np.zeros(nv)))).ravel()
            return np.concatenate([aero, [float(external[n][1].get(lab, 0.0)) for n in external]]) @ T

        xf = np.zeros(nt)
        for n, val in fixed.items():
            xf[vnames.index(n)] = val
        b = -self.M @ a - A @ xf
        J = self.jig_terms(w0)
        if J is not None:
            b = b + q * J["Q"]                                # jig-shape airloads (constant column at 1)
        nf = len(free)
        # unknown accelerations: the column of the generalized mass M a_k acts like a trim variable
        Ac = np.column_stack([A[:, jf]] + [self.M[:, self.index(m)][:, None] for m in acc_modes])
        if ie:
            try:
                X = np.linalg.solve(A[np.ix_(ie, ie)], np.column_stack([Ac[ie], b[ie]]))
            except np.linalg.LinAlgError as e:
                raise TrimError(f"the elastic equations K - q Q_ee are singular at q = {q:.6g} (divergence "
                                f"dynamic pressure)") from e
            Xf, xb = X[:, :nf], X[:, nf]
            R = Ac[ir] - A[np.ix_(ir, ie)] @ Xf
            r = b[ir] - A[np.ix_(ir, ie)] @ xb
        else:
            Xf, xb = np.zeros((0, nf)), np.zeros(0)
            R, r = Ac[ir], b[ir]
        eqs = self.equations()
        # equations nothing acts on are satisfied identically
        rn = np.linalg.norm(R, axis=1) if nf else np.zeros(len(ir))
        scale = max(float(rn.max()) if rn.size else 0.0, float(np.abs(r).max()) if r.size else 0.0, 1e-300)
        keep = [i for i in range(len(ir)) if rn[i] > 1e-9 * scale or abs(r[i]) > 1e-9 * scale]
        dropped = [eqs[i] for i in range(len(ir)) if i not in keep]
        dead_eq = [eqs[i] for i in keep if rn[i] <= 1e-9 * scale]
        if dead_eq:
            raise TrimError(f"no free variable acts on the {', '.join(dead_eq)} equation(s), which carry a load: "
                            f"free a variable that produces {', '.join(dead_eq)} (free: {', '.join(free) or 'none'})")
        R, r, eqs = R[keep], r[keep], [eqs[i] for i in keep]
        neq = len(keep)
        rs = rn[keep]
        Rs, rr = R / rs[:, None], r / rs                      # row-scaled equations
        if neq:
            cn = np.linalg.norm(Rs, axis=0)
            dead = [free[j] for j in range(nf) if cn[j] <= 1e-9 * cn.max()]
            if dead:
                raise TrimError(f"free variable(s) {', '.join(dead)} produce no force in any trim equation "
                                f"({', '.join(eqs)}): the trim is singular. Fix them (trim_fixed) or free a variable "
                                f"that acts on these equations")
        if nf < neq:
            raise TrimError(f"{neq} trim equations ({', '.join(eqs)}) but only {nf} free variable(s) "
                            f"({', '.join(free) or 'none'}): free {neq - nf} more (alpha, beta, a rate or a control), "
                            f"or prescribe the matching load factor / acceleration instead")
        if neq:
            sv = np.linalg.svd(Rs / cn[None, :], compute_uv=False)
            if sv[neq - 1] <= 1e-9 * sv[0]:
                raise TrimError(f"the trim equations ({', '.join(eqs)}) are linearly dependent for the free variables "
                                f"({', '.join(free)}): two of them act in the same way (e.g. alpha and a rigid pitch "
                                f"angle), or none separates two equations")
        lo = np.array([(limits or {}).get(n, (-np.inf, np.inf))[0] for n in free], float)
        hi = np.array([(limits or {}).get(n, (-np.inf, np.inf))[1] for n in free], float)
        if np.any(lo > hi):
            raise TrimError("control limits: lower limit above upper limit for "
                            + ", ".join(n for n, l, h in zip(free, lo, hi) if l > h))
        tol = 1e-9

        def load_terms(lab):
            """``(g, c)``: the load is ``g u + c`` after condensing the elastic modes."""
            row = load_row(lab)
            g = np.concatenate([row[jf], np.zeros(len(afree))]) - row[ie] @ Xf
            if lab in self.inertia_rows:
                g = g + np.concatenate([np.zeros(len(jf)), [self.inertia_rows[lab][self.index(m)]
                                                            for m in acc_modes]])
            c = row @ xf + row[ie] @ xb
            if J is not None:
                c += q * J["loads"].get(lab, 0.0)
            if lab in self.inertia_rows:
                c += self.inertia_rows[lab] @ a
            return g, float(c)

        # inequality rows lo <= G u + g0 <= hi: the free variables, then the constrained loads (each divided by
        # its scale ``sc`` so that one tolerance serves radians and newton metres)
        u_ref = np.linalg.lstsq(Rs, rr, rcond=None)[0] if neq else np.zeros(nf)
        glab, G, g0, sc = list(free), np.eye(nf), np.zeros(nf), np.ones(nf)
        for lab, (cl, ch) in (constraints or {}).items():
            if cl > ch:
                raise TrimError(f"constraint {lab}: lower bound {cl:g} above upper bound {ch:g}")
            g, c = load_terms(lab)
            s = max(abs(c), float(np.abs(g) @ np.abs(u_ref)))          # the size of the load in this trim, not of its bounds
            s = s if s > 0 else 1.0
            glab.append(lab)
            G, g0, sc = np.vstack([G, g / s]), np.append(g0, c / s), np.append(sc, s)
            lo, hi = np.append(lo, cl / s), np.append(hi, ch / s)
        ng = len(glab)

        def outside_rows(u):
            y = G @ u + g0
            return [i for i in range(ng) if y[i] < lo[i] - tol * max(1.0, abs(lo[i])) or
                    y[i] > hi[i] + tol * max(1.0, abs(hi[i]))]

        def outside(u):
            return [glab[i] for i in outside_rows(u)]

        def on_limit(u):
            act, y = {}, G @ u + g0
            for i in range(ng):
                if np.isfinite(hi[i]) and y[i] >= hi[i] - 1e-6 * max(1.0, abs(hi[i])):
                    act[i] = hi[i]
                elif np.isfinite(lo[i]) and y[i] <= lo[i] + 1e-6 * max(1.0, abs(lo[i])):
                    act[i] = lo[i]
            return act

        active, mult, objective, kind, wts, quad = {}, {}, 0.0, "determined", {}, None
        if nf == neq:
            u = np.linalg.solve(Rs, rr) if neq else np.zeros(0)
            bad = outside_rows(u)
            if bad:
                y = G @ u + g0
                raise TrimError("the trim solution is outside the control limits and there is no redundant free "
                                "variable to redistribute: " + ", ".join(
                                    f"{glab[i]} = {y[i] * sc[i]:.6g} (limits {lo[i] * sc[i]:.6g} .. "
                                    f"{hi[i] * sc[i]:.6g})" for i in bad))
        else:
            kind = "minimum"
            struct = set(self.names[:self.ns])
            w = np.array([(weights or {}).get(n, 0.0 if (n in STATE_VARIABLES or n in struct or n in afree
                                                         or n in external) else 1.0)
                          for n in free], float)
            if np.any(w < 0):
                raise TrimError("trim weights must be >= 0")
            wts = dict(zip(free, w.tolist()))
            Drows = [math.sqrt(w[j]) * np.eye(nf)[j] for j in range(nf) if w[j] > 0]
            d0 = [0.0] * len(Drows)
            for lab, wl in (load_weights or {}).items():
                lu, l0 = load_terms(lab)
                Drows.append(math.sqrt(wl) * lu)
                d0.append(math.sqrt(wl) * l0)
            D, d0 = np.array(Drows).reshape(len(Drows), nf), np.array(d0, float)
            H, h, h0 = None, None, 0.0
            if quadratic is not None:                       # term u' H u + 2 h' u + h0
                E = np.zeros((nt, nf + 1))
                E[:, nf] = xf
                E[jf, np.arange(len(jf))] = 1.0
                if ie:
                    E[ie] = np.column_stack([-Xf, xb])
                B = np.asarray(quadratic(np.vstack([(T @ E)[:nv], np.eye(nf + 1)[nf]])), float)
                H, h, h0 = 0.5 * (B + B.T)[:nf, :nf], 0.5 * (B + B.T)[:nf, nf], float(B[nf, nf])

            def value(u):
                f = float(np.sum((D @ u + d0) ** 2))
                return f if H is None else f + float(u @ H @ u + 2.0 * h @ u + h0)

            def slope(u):
                g = 2.0 * D.T @ (D @ u + d0)
                return g if H is None else g + 2.0 * (H @ u + h)

            def nullspace(Aeq, beq):
                U, s, Vt = np.linalg.svd(Aeq, full_matrices=True)
                rank = int(np.sum(s > 1e-11 * s[0])) if s.size else 0
                up = Vt[:rank].T @ ((U[:, :rank].T @ beq) / s[:rank])
                return up, Vt[rank:].T, float(np.linalg.norm(Aeq @ up - beq))

            def solve_eq(act):
                """Exact minimum with the limits in ``act`` (index -> bound value) held as equalities."""
                Aeq = np.vstack([Rs] + [G[i][None, :] for i in act])
                beq = np.concatenate([rr, [act[i] - g0[i] for i in act]])
                up, N, res = nullspace(Aeq, beq)
                if res > 1e-8 * max(1.0, float(np.linalg.norm(beq))):
                    return None
                if N.shape[1] and H is not None:
                    A2 = N.T @ (D.T @ D + H) @ N
                    ev = np.linalg.eigvalsh(A2)
                    if ev[0] <= 1e-10 * max(ev[-1], 0.0) or ev[-1] <= 0.0:
                        raise TrimError(
                            "the drag has no single minimum for the redundant free variables (" + ", ".join(free)
                            + "): give a positive weight (trim_weights) to one of them, or use another trim_objective")
                    up = up - N @ np.linalg.solve(A2, 0.5 * N.T @ slope(up))
                elif N.shape[1]:
                    z, _, rank, _ = np.linalg.lstsq(D @ N, -(D @ up + d0), rcond=None)
                    if rank < N.shape[1]:
                        raise TrimError(
                            "the redundant free variables are not determined by the objective: give a positive "
                            "weight (trim_weights) to " + ", ".join(n for n in free if wts.get(n, 0.0) == 0.0))
                    up = up + N @ z
                g = slope(up)
                lam = np.linalg.lstsq(Aeq.T, -g, rcond=None)[0]
                return up, dict(zip(act, lam[neq:]))

            u, _ = solve_eq({})
            if outside(u):
                up, N, _ = nullspace(Rs, rr)
                m = N.shape[1]
                rows_ub, b_ub = [], []
                GN, yp = G @ N, G @ up + g0
                for i in range(ng):
                    if np.isfinite(hi[i]):
                        rows_ub.append(np.append(GN[i], -1.0))
                        b_ub.append(hi[i] - yp[i])
                    if np.isfinite(lo[i]):
                        rows_ub.append(np.append(-GN[i], -1.0))
                        b_ub.append(yp[i] - lo[i])
                lp = linprog(np.append(np.zeros(m), 1.0), A_ub=np.array(rows_ub), b_ub=np.array(b_ub),
                             bounds=[(None, None)] * m + [(0.0, None)], method="highs")
                if lp.status != 0 or lp.x[-1] > 1e-9:
                    need = float(lp.x[-1]) if lp.status == 0 else float("nan")
                    raise TrimError(
                        "no trim inside the control limits (" + ", ".join(
                            f"{n} {l * f:.6g} .. {h * f:.6g}" for n, l, h, f in zip(glab, lo, hi, sc)
                            if np.isfinite(l) or np.isfinite(h)) + f"): every limit would have to be widened by "
                        f"{need:.6g}" + (" (loads: that fraction of the bound)" if ng > nf else "") + "; the minimum solution without limits is " + ", ".join(
                            f"{n} = {x:.6g}" for n, x in zip(free, u)))
                cons = [{"type": "ineq", "fun": lambda z, i=i: hi[i] - yp[i] - GN[i] @ z,
                         "jac": lambda z, i=i: -GN[i]} for i in range(ng) if np.isfinite(hi[i])] + \
                       [{"type": "ineq", "fun": lambda z, i=i: yp[i] + GN[i] @ z - lo[i],
                         "jac": lambda z, i=i: GN[i]} for i in range(ng) if np.isfinite(lo[i])]
                sq = minimize(lambda z: value(up + N @ z), lp.x[:m],
                              jac=lambda z: N.T @ slope(up + N @ z), constraints=cons, method="SLSQP",
                              options={"ftol": 1e-15, "maxiter": 500})
                u = up + N @ sq.x
                # exact solution on the active set (a limit whose multiplier has the wrong sign is released,
                # a limit violated by the exact solution is added)
                act = on_limit(u)
                for _ in range(2 * ng + 2):
                    sol = solve_eq(act)
                    if sol is None:
                        break
                    ue, lam = sol
                    mu = {i: (lam[i] if act[i] == hi[i] else -lam[i]) for i in act}
                    worst = min(mu, key=mu.get) if mu else None
                    if worst is not None and mu[worst] < -1e-9 * (1.0 + max(abs(x) for x in mu.values())):
                        act.pop(worst)
                        continue
                    ye = G @ ue + g0
                    newly = [i for i in range(ng) if i not in act and (ye[i] > hi[i] + tol or ye[i] < lo[i] - tol)]
                    if newly:
                        act.update({i: (hi[i] if ye[i] > hi[i] else lo[i]) for i in newly})
                        continue
                    u, mult = ue, {glab[i]: float(mu[i]) / sc[i] for i in act}
                    break
                if outside(u):
                    raise TrimError("the bounded minimum trim did not converge inside the limits")
                act = on_limit(u)
                active = {glab[i]: ("upper" if act[i] == hi[i] else "lower") for i in act}
            objective = value(u)
            if H is not None:
                quad = float(u @ H @ u + 2.0 * h @ u + h0)
        xi = xf.copy()
        xi[jf] = u[:len(jf)]
        if ie:
            xi[ie] = xb - Xf @ u
        xall = T @ xi                                        # scheduled controls + external magnitudes
        xi = xall[:nv]
        for k, m in enumerate(acc_modes):                    # solved accelerations (structural sense)
            a[self.index(m)] = u[len(jf) + k]
        res = GeneralTrimResult(q, self.names, xi)
        res.external = {n: float(x) for n, x in zip(external, xall[nv:])}
        res.constraint_values = {lab: float((G[i] @ u + g0[i]) * sc[i])
                                 for i, lab in enumerate(glab) if i >= nf}
        res.forces = q * self.Q0 @ xi
        if J is not None:
            res.forces = res.forces + q * J["Q"]
        if self.cp0 is not None:
            res.cp = self.cp0 @ xi
            if J is not None and J["cp"] is not None:
                res.cp = res.cp + J["cp"]
        if stations:
            for lab, row in self.load_rows.items():
                val = q * np.real(row) @ xi + sum(external[n][1].get(lab, 0.0) * x for n, x in res.external.items())
                if J is not None:
                    val += q * J["loads"][lab]
                if lab in self.inertia_rows:
                    val += self.inertia_rows[lab] @ a
                res.loads[lab] = float(val)
            for lab, row in self.stiffness_rows.items():
                res.loads[lab + ".mdm"] = float(row @ xi[:self.ns])
        res.equations, res.dropped, res.free, res.kind = eqs, dropped, free, kind
        res.active, res.multipliers, res.objective, res.weights = active, mult, objective, wts
        res.quadratic_value = quad
        res.R, res.r = R, r
        res.accel = {self.names[i]: float(a[i]) for i in range(self.ns) if a[i] != 0.0}
        ma = self.M @ a
        eq = A0 @ xall + ma if J is None else A0 @ xall + ma - q * J["Q"]
        res.residual = float(np.linalg.norm(eq) / max(float(np.linalg.norm(ma)),
                                                      float(np.linalg.norm(res.forces)), 1e-300))
        return res

    # ------------------------------------------------------------------ stability / control derivatives
    def derivatives(self, q: float, variables, rows: dict, attach=None, w0=None, w0_rows=None) -> "Derivatives":
        """Rigid, flexible-restrained and flexible-unrestrained derivatives of the outputs ``rows``.

        ``rows``: ``{coefficient: (nv,) aerodynamic row per unit variable}`` (e.g. :func:`coefficient_rows`:
        C_L, C_m, C_l, C_n, C_Y integrated from the steady box pressures, so that all of them exist whatever
        rigid modes the model has).  ``variables``: the trim variables (alpha, beta, rates, controls).

        With the structural coordinates split into rigid ``r`` and elastic ``e``, the steady equations are ::

            rigid    :  M_rr a_r              = q (Q_re eta_e + Q_rx x)
            elastic  :  K_ee eta_e + M_er a_r = q (Q_ee eta_e + Q_ex x)

        (``a_r``: rigid-body accelerations including gravity; the elastic coordinates are constant) and an
        output coefficient is ``C = c_x x + c_e eta_e``.

        * **rigid**: ``dC/dx = c_x``.
        * **flexible restrained**: the structure is held at the reference point and deforms under the
          airloads only - no inertia relief (``a_r = 0`` in the elastic equations)::

              eta_e = (K_ee - q Q_ee)^-1 q Q_ex x      ->   dC/dx = c_x + c_e (K_ee - q Q_ee)^-1 q Q_ex

          This needs elastic shapes that vanish at the reference point.  ``attach`` (n_rigid, n_elastic) is
          the rigid-body motion of the reference point in each elastic shape (:func:`reference_attachment`);
          the model is first transformed with it (:meth:`transformed`).  Without ``attach`` the elastic shapes
          are taken as given (correct for attached / cantilever modes such as the demo aircraft; for free-free
          normal modes the "restrained" values are then the mean-axes ones).  The matching *inertial*
          derivatives ``dC/da_r = -c_e (K_ee - q Q_ee)^-1 M_er`` are returned in ``inertial``.
          The restrained solution is a Ritz approximation in the elastic shapes given: it equals Nastran's
          (u_r = 0 at the SUPORT point, eq. 2-116 of the Aeroelastic Analysis User's Guide) only if those
          shapes can carry the point reaction at the reference, e.g. the l-set DOFs of a model that keeps the
          support DOFs.  Free-free normal modes of a model with the support point condensed cannot: on the
          HA144A airplane the complete 6-mode basis gives restrained inertial derivatives 7 - 24 % low and
          the other restrained ones 2 - 5 % off at high q, while the unrestrained values and the trim are
          unchanged (validation/fsw_airplane/ha144a_trim.py).  The route (``trim`` / ``derivatives``) therefore
          passes, for an FE model, the direct static basis of :func:`flaap.restrained.support_basis` (``loads``):
          held static responses to the rigid inertia loads and to every spline load, which make both the
          restrained and the unrestrained values those of the direct static FE solution.
        * **flexible unrestrained** (free-flying, with inertia relief): the airloads are balanced by the
          inertia loads of the rigid accelerations ``a_r = M_rr^-1 q (Q_re eta_e + Q_rx x)``.  Eliminating
          ``a_r`` from the elastic equations is the same as writing them in *mean axes*, ``phi_e' = phi_e -
          Phi_r M_rr^-1 M_re`` (then ``M_er' = Phi_e'^T M Phi_r = 0`` and the inertia loading drops out), with
          the variables ``x`` (alpha, beta, rates) measured in those mean axes::

              dC/dx = c_x + c_e' (K_ee - q Q_ee')^-1 q Q_ex'

          so no inertial derivatives remain.  This is the definition of Rodden and Love (J. Aircraft 22, 1985)
          used by MSC Nastran SOL 144; restrained and unrestrained values coincide when the elastic shapes of
          the reference frame carry no rigid-body momentum (``M_er = 0``).

        Only the rigid modes present take part in the inertia relief (as the SUPORT degrees of freedom).

        ``w0`` (jig-shape normalwash, :meth:`jig_terms`) adds the *intercepts* ``C_0`` (all trim variables
        zero: C_L0, C_m0, ...; the REF.COEFF line of Nastran) in the three forms, ``c_w + c_e eta_e0`` with
        ``eta_e0 = (K_ee - q Q_ee)^-1 q Q_ew`` in the restrained / mean-axes coordinates; ``w0_rows``
        ``{coefficient: value}`` is the rigid part ``c_w`` (coefficients of the ``w0`` pressure alone, e.g.
        :func:`coefficient_rows` of ``jig_terms(w0)['cp']``), unless ``w0`` already carries ``rows``."""
        ir, ie = self._split()
        variables = list(variables)
        coefs = list(rows)
        Rm = np.array([np.real(np.asarray(rows[c], float)) for c in coefs]).reshape(len(coefs), self.nv)
        jv = [self.index(n) for n in variables]
        rigid = Rm[:, jv]
        J = self.jig_terms(w0)
        cw = None
        if J is not None:
            rw = dict(J["rows"])
            rw.update(w0_rows or {})
            missing = [c for c in coefs if c not in rw]
            if missing:
                raise ValueError(f"w0: the coefficient(s) {', '.join(missing)} of the jig-shape pressure are needed "
                                 f"for the intercepts: pass w0_rows {{coefficient: value}}")
            cw = np.array([float(rw[c]) for c in coefs])

        def flexible(C):
            T = self._tfull(C)
            sa, Rt = self.transformed(C), Rm @ T
            if not ie:
                return rigid.copy(), np.zeros((len(coefs), len(ir))), (None if cw is None else cw.copy())
            E = sa.K[np.ix_(ie, ie)] - q * sa.Q0[np.ix_(ie, ie)]
            sol = np.linalg.solve(E, np.column_stack([q * sa.Q0[np.ix_(ie, jv)], -sa.M[np.ix_(ie, ir)]]))
            c0 = None
            if cw is not None:                                  # separate solve: no effect on the other columns
                Qw = T[:self.ns, :self.ns].T @ J["Q"]
                c0 = cw + Rt[:, ie] @ np.linalg.solve(E, q * Qw[ie])
            return Rt[:, jv] + Rt[:, ie] @ sol[:, :len(jv)], Rt[:, ie] @ sol[:, len(jv):], c0

        C0 = np.zeros((len(ir), len(ie))) if attach is None else np.asarray(attach, float)
        restrained, inertial, z_res = flexible(C0)
        unrestrained, _, z_unr = flexible(self.mean_axes_matrix())
        icpt = {} if cw is None else {"rigid": cw, "restrained": z_res, "unrestrained": z_unr}
        return Derivatives(q, variables, coefs, rigid, restrained, unrestrained, inertial, list(self.rigid_names),
                           intercept=icpt)


# ----------------------------------------------------------------------
def divergence(K, Q0) -> float | None:
    """Smallest positive real ``q`` with ``det(K - q Q0) = 0``."""
    try:
        lam = np.linalg.eigvals(np.linalg.solve(K, np.real(Q0)))     # K^-1 Q0 v = (1/q) v
    except np.linalg.LinAlgError:
        raise InputError("The elastic modes contain a motion without stiffness (a rigid-body mode of a free-flying "
                         "model), so the static deformation is not defined.", field_name="rigid_body_axes",
                         hint="rigid_body_axes plunge, pitch   # the free motions of the model; or clamp the structure"
                         ) from None
    lam = lam[np.abs(lam.imag) < 1e-8 * np.maximum(np.abs(lam), 1e-30)].real
    lam = lam[lam > 0]
    return float(1.0 / lam.max()) if lam.size else None


def divergence_mode(K, Q0):
    """``(q_D, eta_D)``: divergence dynamic pressure and its mode (K eta = q_D Re Q0 eta), the mode
    normalised to max |eta| = 1; ``(None, None)`` when there is no divergence."""
    lam, vec = np.linalg.eig(np.linalg.solve(K, np.real(Q0)))
    ok = (np.abs(lam.imag) < 1e-8 * np.maximum(np.abs(lam), 1e-30)) & (lam.real > 0)
    if not ok.any():
        return None, None
    i = np.where(ok)[0][np.argmax(lam.real[ok])]
    e = np.real(vec[:, i])
    e = e / e[np.argmax(np.abs(e))]
    return float(1.0 / lam.real[i]), e


def control_effectiveness(Kee, Qee, Qec, row_e, row_c, q):
    """Flexible / rigid ratio of a control derivative.

    ``Kee, Qee``: elastic stiffness and steady GAF; ``Qec``: elastic GAF
    column of the control; ``row_e``, ``row_c``: the output's aero row
    (e.g. rolling moment) for elastic modes and the control.
    """
    q = np.atleast_1d(np.asarray(q, float))
    out = []
    for qq in q:
        eta = np.linalg.solve(Kee - qq * Qee, qq * Qec)
        out.append(1.0 + (row_e @ eta) / row_c)
    out = np.array(out)
    return out if out.size > 1 else float(out[0])


def reversal(Kee, Qee, Qec, row_e, row_c, q_max: float, n: int = 400) -> float | None:
    """First control-effectiveness zero up to ``q_max``, strictly before divergence.

    The pole of ``(Kee - q Qee)^-1`` at divergence can change sign without
    passing through zero.  It must never be bracketed as a reversal root.
    Leave a small relative margin to avoid solving the singular endpoint.
    """
    qd = divergence(Kee, Qee)
    q_limit = min(q_max, qd * (1.0 - 1e-8)) if qd is not None else q_max
    if q_limit <= 0:
        return None
    qs = np.linspace(0.0, q_limit, n)
    eff = control_effectiveness(Kee, Qee, Qec, row_e, row_c, qs)
    s = np.where(np.sign(eff[1:]) != np.sign(eff[:-1]))[0]
    if not s.size:
        return None
    i = s[0]
    f = lambda qq: control_effectiveness(Kee, Qee, Qec, row_e, row_c, qq)  # noqa: E731
    return float(brentq(f, qs[i], qs[i + 1]))


def lift_coefficient(mesh, cp: np.ndarray, sref: float) -> float:
    """CL of the modelled surfaces from box pressures (z-force / q S)."""
    return float(np.sum(cp * mesh.area * mesh.normal[:, 2]) / sref)


def coefficient_vectors(area, normal, point, sref: float, cref: float, span: float, ref, symmetry: str = "none") -> dict:
    """``{CL, CY, Cm, Cl, Cn} -> (N,)``: coefficient per unit pressure on each panel that carries q Cp A n at ``point``
    (signs of :func:`coefficient_rows`; for body panels with outward normals give ``-normal``)."""
    fz, fy, fx = area * normal[:, 2], area * normal[:, 1], area * normal[:, 0]
    x, y, z = (point - np.asarray(ref, float)).T
    rows = {"CL": fz / sref, "CY": fy / sref, "Cm": (z * fx - x * fz) / (sref * cref),
            "Cl": -(y * fz - z * fy) / (sref * span), "Cn": -(x * fy - y * fx) / (sref * span)}
    for c in {"symmetric": ("CY", "Cl", "Cn"), "antisymmetric": ("CL", "Cm")}.get(symmetry, ()):
        rows[c] = np.zeros(len(fz))
    return rows


def coefficient_rows(mesh, cp0, sref: float, cref: float, span: float, x_ref: float,
                     y_ref: float = 0.0, z_ref: float = 0.0) -> dict:
    """Rows ``{CL, CY, Cm, Cl, Cn} -> (nv,)`` of the aerodynamic coefficients per unit variable.

    Integrated from the steady box pressures ``cp0`` (N, nv) (force on a box = q dCp A n, at the box
    quarter-chord point), about the reference point (x_ref, y_ref, z_ref), in the flight-mechanics sense:

    * ``CL`` lift (+z, up) / (q S); the body-axis ``C_Z = -C_L``
    * ``CY`` side force to the right (+y) / (q S)
    * ``Cm`` pitching moment, nose up / (q S c_ref)
    * ``Cl`` rolling moment, RIGHT WING DOWN / (q S b)
    * ``Cn`` yawing moment, NOSE RIGHT / (q S b)

    ``sref`` is the *modelled* reference area (half area of a half model) and ``span`` the full span b, so
    the coefficients are those of the complete aircraft: for ``symmetry symmetric`` the lateral rows
    (CY, Cl, Cn) are zero, for ``antisymmetric`` the longitudinal ones (CL, Cm).  (A fin lying in the
    symmetry plane of a half model is counted with the same factor as the wing.)  A single pressure column
    ``cp0`` (N,) gives scalar coefficients."""
    cp0 = np.real(np.asarray(cp0))
    if cp0.ndim == 1:
        return {c: float(r[0]) for c, r in coefficient_rows(mesh, cp0[:, None], sref, cref, span, x_ref,
                                                            y_ref, z_ref).items()}
    fz = mesh.area * mesh.normal[:, 2]
    fy = mesh.area * mesh.normal[:, 1]
    x = mesh.force_point[:, 0] - x_ref
    y = mesh.force_point[:, 1] - y_ref
    z = mesh.force_point[:, 2] - z_ref
    rows = {"CL": fz @ cp0 / sref,
            "CY": fy @ cp0 / sref,
            "Cm": -(x * fz) @ cp0 / (sref * cref),
            "Cl": -(y * fz - z * fy) @ cp0 / (sref * span),
            "Cn": -(x * fy) @ cp0 / (sref * span)}
    sym = getattr(mesh, "symmetry", "none")
    zero = {"symmetric": ("CY", "Cl", "Cn"), "antisymmetric": ("CL", "Cm")}.get(sym, ())
    for c in zero:
        rows[c] = np.zeros(cp0.shape[1])
    return rows


def body_coefficient_rows(bp, cb, sref: float, cref: float, span: float, ref, symmetry: str = "none") -> dict:
    """The rows of :func:`coefficient_rows` for the panels of the bodies: ``cb`` (Nb, nv) body Cp per unit variable,
    ``bp`` the :class:`~flaap.aero.zona6.BodyPanels` (outward normals, so a panel carries the force -q Cp A n)."""
    cb = np.real(np.asarray(cb))
    ref = np.asarray(ref, float)
    r = bp.centroid - np.array([ref[0], ref[1] if ref.size > 1 else 0.0, ref[2] if ref.size > 2 else 0.0])
    f = -(bp.area[:, None] * bp.normal)                          # force / (q Cp) of a panel
    m = np.cross(r, f)
    rows = {"CL": f[:, 2] @ cb / sref, "CY": f[:, 1] @ cb / sref, "Cm": m[:, 1] @ cb / (sref * cref),
            "Cl": -m[:, 0] @ cb / (sref * span), "Cn": -m[:, 2] @ cb / (sref * span)}
    for c in {"symmetric": ("CY", "Cl", "Cn"), "antisymmetric": ("CL", "Cm")}.get(symmetry, ()):
        rows[c] = np.zeros(cb.shape[1])
    return rows


def aircraft_coefficient_rows(mesh, table, sref: float, cref: float, span: float, ref) -> dict:
    """:func:`coefficient_rows` of every column of a steady GAF table for the complete aircraft: the lifting-surface
    boxes and, in a table with bodies (``table.zona6_bodies``), the body panels instead of the carry-through boxes
    inside a body.  These are the loads of the generalized forces, so the row of a rigid-body mode agrees with it."""
    i0 = int(np.argmin(np.abs(table.k)))
    cp = np.real(table.cp[i0])
    zb = getattr(table, "zona6_bodies", None)
    if zb is None:
        return coefficient_rows(mesh, cp, sref, cref, span, *ref)
    rows = coefficient_rows(mesh, cp * ~zb["interior"][:, None], sref, cref, span, *ref)
    add = body_coefficient_rows(zb["bodies"], zb["cp"][i0], sref, cref, span, ref, getattr(mesh, "symmetry", "none"))
    return {c: rows[c] + add[c] for c in rows}


def reference_attachment(nodes, shapes_elastic, ref, kinds) -> np.ndarray:
    """``C`` (n_rigid, n_elastic): rigid-body motion of the reference point in each elastic shape.

    ``shapes_elastic`` (Nn, 6, ne) nodal DOFs ``[ux, uy, uz, rx, ry, rz]``; the motion of the structural
    node nearest to ``ref`` is carried to ``ref`` (``u + theta x (ref - node)``).  ``kinds``: the rigid
    modes of the model (unit motions about ``ref``: surge, lateral / sway, plunge, roll, pitch, yaw).
    ``StaticAeroelastic.transformed(C)`` then holds the elastic shapes at the reference point, which is
    what the *restrained* derivatives of :meth:`StaticAeroelastic.derivatives` refer to (``attach=C``)."""
    dof = {"surge": 0, "lateral": 1, "sway": 1, "plunge": 2, "roll": 3, "pitch": 4, "yaw": 5}
    nodes = np.asarray(nodes, float)
    ref = np.asarray(ref, float)
    i = int(np.argmin(np.linalg.norm(nodes - ref[None, :], axis=1)))
    s = np.asarray(shapes_elastic, float)[i]                    # (6, ne)
    d = ref - nodes[i]
    u = s[:3] + np.cross(s[3:].T, d[None, :]).T
    six = np.vstack([u, s[3:]])
    return np.array([six[dof[k]] for k in kinds]).reshape(len(list(kinds)), six.shape[1])


def neutral_point(CL_alpha: float, Cm_alpha: float, x_ref: float, c_ref: float) -> float:
    """x of the neutral point (aerodynamic centre of the whole aircraft): ``x_ref - c_ref Cm_alpha / CL_alpha``
    (x downstream, Cm nose up about ``x_ref``)."""
    return float(x_ref - c_ref * Cm_alpha / CL_alpha)


def trim_parameter_modes(mesh, ref, kinds, cref: float, span: float):
    """Aero columns (:class:`~flaap.aero.gaf.AeroModes`) of the trim parameters in the flight-mechanics sense.

    ``kinds`` from ``STATE_VARIABLES``; one unit of each variable is

    * ``alpha``      1 rad incidence (nose up / wind from below)
    * ``beta``       1 rad sideslip, wind from the right
    * ``pitch_rate`` ``q c_ref / (2 V) = 1``, nose-up rate about ``ref``
    * ``roll_rate``  ``p b / (2 V) = 1``, RIGHT WING DOWN rate (helix angle)
    * ``yaw_rate``   ``r b / (2 V) = 1``, NOSE RIGHT rate about ``ref``

    (``ref`` = (x, y) or x of the point the rates turn about; ``span`` the full span b).  The roll and yaw
    rate columns are minus those of :func:`~flaap.aero.gaf.rigid_aero_modes`, whose rotations follow the
    structural axes (roll right wing up, yaw nose left), so that the derivatives have their usual signs
    (C_l_p < 0, C_n_r < 0, C_n_beta > 0 with a fin aft)."""
    from .aero.gaf import AeroModes, rigid_aero_modes
    ref = np.atleast_1d(np.asarray(ref, float))
    x0, y0 = float(ref[0]), float(ref[1]) if ref.size > 1 else 0.0
    n = mesh.area.shape[0]
    out = AeroModes(np.zeros((n, 0)), np.zeros((n, 0)), np.zeros((n, 0)), [])
    for k in kinds:
        if k in ("alpha", "beta"):
            m = rigid_aero_modes(mesh, x0, (k,), y_ref=y0)
        elif k == "pitch_rate":
            m = rigid_aero_modes(mesh, x0, (k,), y_ref=y0, bref=0.5 * cref)
        elif k in ("roll_rate", "yaw_rate"):
            m = rigid_aero_modes(mesh, x0, (k,), y_ref=y0, bref=0.5 * span)
            m = AeroModes(-m.h_c, -m.hx_c, -m.h_f, [k])
        else:
            raise ValueError(f"unknown trim parameter {k!r}; use {', '.join(STATE_VARIABLES)}")
        out = out + m
    return out


def jig_mode(w0, name: str = JIG):
    """The jig-shape normalwash ``w0`` (N,) as one aero column (h = 0, slope = w0; the ``alpha`` convention of
    :func:`~flaap.aero.gaf.rigid_aero_modes`), to append to the aero modes before the GAF table; its column
    of the steady table gives the precomputed ``w0`` terms of :meth:`StaticAeroelastic.jig_terms`."""
    from .aero.gaf import AeroModes
    w = np.real(np.asarray(w0, float)).ravel()
    z = np.zeros((w.size, 1))
    return AeroModes(z, w[:, None], z.copy(), [name])


def load_operators(mesh, stations, table=None) -> dict:
    """Station loads per unit q per box dCp, ``label -> (N,)`` (``load_ops`` of :class:`StaticAeroelastic`).  With a
    wing-body ``table`` the carry-through boxes inside a body are zero (:func:`body_load_operators` has their load)."""
    from .loads import aero_load_matrix
    zb = getattr(table, "zona6_bodies", None)
    ops = {}
    for st in stations:
        T = aero_load_matrix(mesh, st)
        for lab, r in zip(st.labels, T if zb is None else T * ~zb["interior"][None, :]):
            ops[lab] = r
    return ops


def body_load_operators(mesh, stations, table) -> dict:
    """Station loads per unit q per body panel Cp, ``label -> (Nb,)``; empty for a table without bodies."""
    from .loads import body_load_matrix
    zb = getattr(table, "zona6_bodies", None)
    if zb is None or not stations:
        return {}
    return dict(zip([lab for st in stations for lab in st.labels], body_load_matrix(zb, mesh, stations)))


def load_rows_from_table(table, mesh, stations) -> dict:
    """Steady aero station rows ``label -> (nv,)`` per unit q from a table: the boxes beyond the cut and, in a table
    with bodies, the body panels beyond it instead of the carry-through boxes."""
    i0 = int(np.argmin(np.abs(table.k)))
    cp = np.real(table.cp[i0])
    rows = {lab: op @ cp for lab, op in load_operators(mesh, stations, table).items()}
    for lab, op in body_load_operators(mesh, stations, table).items():
        rows[lab] = rows[lab] + op @ np.real(table.zona6_bodies["cp"][i0][:, :cp.shape[1]])
    return rows
