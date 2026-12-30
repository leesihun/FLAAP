"""Elastic control-surface hinge DOF for flutter / gust (any structure, any aero mesh).

By default a control surface defined on an aero surface (``controlN``) is just a group of boxes of the
wing: in flutter those boxes follow the wing modes through the wing spline (the control is rigidly
attached).  Control rotation columns are added only as *inputs* for trim / maneuver / ASE.

``hinge_dof <control>`` makes the control rotation ``delta`` (TE down, rad; the same column as
:func:`flaap.aero.gaf.control_aero_mode`) an elastic generalized coordinate appended to the modal
coordinates ``[q_1..q_n, delta]``:

* stiffness ``K_h`` (``hinge_stiffness``, or from the uncoupled frequency ``hinge_frequency``:
  ``K_h = I_h (2 pi f_h)^2``), viscous hinge damping ``2 zeta sqrt(K_h I_h)``;
* inertia about the hinge ``I_h`` and inertial coupling ``M_{i,delta}`` to every wing mode;
* the GAF matrix gets the control row (hinge moment) and column, so the aerodynamic hinge moment and the
  control-induced wing loads enter the flutter equations.

Inertia (per box ``j`` of the control, hinge at ``x_h``, gain ``g`` for linked parts)::

    phi_delta(x) = -(x - x_h) g                       normal displacement per unit delta
    S_j = int rho (x - x_h) dA,  I_j = int rho (x - x_h)^2 dA
    M_{i,delta}  = -sum_j g_j [ h_i(x_h) S_j + h_i'(x_h) I_j ]     (h_i linear across the box)
    M_{delta,delta} = sum_j g_j^2 I_j

``control_mass`` spreads a uniform mass over the control boxes (S, I from the box geometry);
``hinge_inertia`` / ``hinge_static_moment`` replace the totals (distributed over the boxes by area).
With only ``hinge_inertia`` the control is taken as mass-balanced (``S = 0``).  As in
:mod:`flaap.models.goland_flap`, the control mass is assumed to be part of the structural model already
(the wing modes are kept); the hinge DOF adds the rotation relative to the wing.
For a symmetric half model all quantities are for the modelled half.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .errors import InputError


@dataclass
class HingeSpec:
    name: str
    frequency_hz: float | None = None
    stiffness: float | None = None
    inertia: float | None = None
    mass: float | None = None
    static_moment: float | None = None
    zeta: float = 0.0


def _per_control(v, key, i, n, more=False):
    """Value of the ``i``-th of ``n`` hinge_dof controls; ``more``: the list may go on (``model ase``: inertia of the
    other actuated controls, after those of hinge_dof)."""
    x = v.get(key)
    if x is None or str(x).strip().lower() in ("", "none"):
        return None
    lst = x if isinstance(x, (list, tuple)) else [x]
    if len(lst) == 1:
        return float(lst[0])
    if len(lst) != n and not (more and len(lst) > n):
        raise InputError(f"{key}: give one value or one per hinge_dof control ({n}), got {len(lst)}", field_name=key)
    return float(lst[i])


def hinge_specs(v: dict, available) -> list[HingeSpec]:
    """Parse ``hinge_dof`` and the per-control hinge keys (one value for all, or one per control)."""
    raw = v.get("hinge_dof")
    if raw in (None, "none", "", []):
        return []
    names = raw if isinstance(raw, list) else [raw]
    names = [str(n) for n in names]
    if names == ["all"]:
        names = list(available)
    miss = [n for n in names if n not in available]
    if miss:
        raise InputError(f"hinge_dof: no control named {', '.join(miss)} on the aero surfaces "
                         f"(controls: {', '.join(available) or 'none'}); define it with controlN",
                         field_name="hinge_dof", hint="hinge_dof " + (", ".join(available) or "none"))
    out = []
    zdef = float(v.get("damping") or 0.0)
    more = v.get("model") == "ase"
    for i, n in enumerate(names):
        z = _per_control(v, "hinge_damping", i, len(names))
        out.append(HingeSpec(n, _per_control(v, "hinge_frequency", i, len(names)),
                             _per_control(v, "hinge_stiffness", i, len(names)),
                             _per_control(v, "hinge_inertia", i, len(names), more),
                             _per_control(v, "control_mass", i, len(names), more),
                             _per_control(v, "hinge_static_moment", i, len(names), more),
                             zdef if z is None else z))
    return out


def box_hinge_moments(mesh, name: str, spec: HingeSpec):
    """(S_j, I_j) per box of the control (zeros elsewhere), kg m and kg m^2 about the local hinge."""
    xh = mesh.control[name]
    on = np.isfinite(xh)
    if not on.any():
        raise InputError(f"hinge_dof {name}: the control has no aero boxes", field_name="hinge_dof")
    area = np.where(on, mesh.area, 0.0)
    frac = area / area.sum()
    d = np.where(on, mesh.center[:, 0] - np.nan_to_num(xh), 0.0)
    c = np.where(on, mesh.chord, 0.0)
    if spec.mass is not None:
        m = spec.mass * frac
        S = m * d
        I = m * (d ** 2 + c ** 2 / 12.0)
    else:
        S = np.zeros(mesh.n)
        I = np.zeros(mesh.n)
    if spec.inertia is not None:
        I = spec.inertia * frac
    if spec.static_moment is not None:
        S = spec.static_moment * frac
    if not I.any():
        raise InputError(f"hinge_dof {name}: give control_mass [kg] or hinge_inertia [kg m^2]",
                         field_name="hinge_inertia", hint="hinge_inertia 0.5")
    return S, I


def coupling_limit(M, Mqd, Idd):
    """``(b, scale)``: ``b = M_q,delta^T M^-1 M_q,delta`` [kg m^2] and the factor ``Idd / b`` by which the control
    mass, inertia and static moment may be scaled together (all three enter ``M_q,delta`` and ``Idd`` linearly:
    ``Idd s - b s^2 > 0``  <=>  ``s < Idd / b``).  The augmented mass matrix ``[[M, M_qd], [M_qd^T, Idd]]`` is
    positive definite exactly when the Schur complement ``Idd - b`` is positive."""
    Mqd = np.asarray(Mqd, float)
    b = float(Mqd @ np.linalg.solve(M, Mqd))
    return b, (Idd / b if b > 0 else float("inf"))


def _not_positive_definite(M, info) -> str:
    """Message of a hinge set whose augmented mass matrix is not positive definite (field words)."""
    try:
        from .launcher.words_spec import label as L
    except Exception:                                               # noqa: BLE001 - core without the launcher
        def L(k):                                                   # noqa: E306
            return k.replace("_", " ").capitalize()
    parts, lims = [], []
    for h in info:
        try:
            b, sc = coupling_limit(M, h["M_qd"], h["I_h"])
        except np.linalg.LinAlgError:
            continue
        if b >= h["I_h"] or len(info) == 1:
            parts.append(f"control {h['name']}: hinge inertia {h['I_h']:.4g} kg m^2 against a coupling to the wing "
                         f"modes of {b:.4g} kg m^2")
            lims.append(sc)
    what = "; ".join(parts) or "the control inertia is smaller than its coupling to the wing modes"
    tail = (f" Raising the {L('control_mass').lower()} or the {L('hinge_inertia').lower()} does not help: the "
            "coupling grows with them faster than the inertia does (the control mass is already part of the wing's "
            "modal masses, so the control must be lighter than the wing modes can carry).")
    lim = min(lims) if lims else float("inf")
    if parts and np.isfinite(lim):
        tail += (f" Scaling the {L('control_mass').lower()}, {L('hinge_inertia').lower()} and "
                 f"{L('hinge_static_moment').lower()} together by less than {lim:.3g} keeps the mass matrix positive "
                 "definite.")
    return ("The mass matrix with the control rotation as a degree of freedom is not positive definite: the hinge "
            f"inertia must exceed its coupling to the wing modes ({what})." + tail)


def hinge_matrices(mesh, modes, specs, M, K, C, hinge_axis="streamwise", log=print):
    """Augment (M, K, C) with one hinge DOF per spec and return (M, K, C, aero columns, info).

    ``modes``: the structural AeroModes (n columns).  The returned AeroModes columns (one per spec)
    are appended to them by the caller."""
    from .aero.gaf import control_aero_mode
    n = M.shape[0]
    nh = len(specs)
    Ma = np.zeros((n + nh, n + nh))
    Ka = np.zeros_like(Ma)
    Ca = np.zeros_like(Ma)
    Ma[:n, :n], Ka[:n, :n], Ca[:n, :n] = M, K, C
    xf, xc = mesh.force_point[:, 0], mesh.colloc[:, 0]
    dx = (xc - xf)[:, None]
    same = np.abs(dx) < 1e-9 * max(np.ptp(mesh.corners[:, :, 0]), 1e-12)   # zona7: both at mid-box
    slope = np.where(same, modes.hx_c, (modes.h_c - modes.h_f) / np.where(same, 1.0, dx))  # (N, n) dh/dx
    cols, info, box = None, [], []
    for a, sp in enumerate(specs):
        col = control_aero_mode(mesh, sp.name, hinge_axis)
        g = -col.hx_c[:, 0]                                        # gain (x cos sweep) per box, 0 off
        col.names = [f"{sp.name} hinge"]
        xh = np.nan_to_num(mesh.control[sp.name])
        S, I = box_hinge_moments(mesh, sp.name, sp)
        h_at_hinge = modes.h_f + (xh - xf)[:, None] * slope         # (N, n)
        Mqd = -((g * S)[:, None] * h_at_hinge + (g * I)[:, None] * slope).sum(axis=0)
        Idd = float((g ** 2 * I).sum())
        box.append((xh, g * S, g * I))
        if sp.stiffness is not None:
            Kh = sp.stiffness
        elif sp.frequency_hz is not None:
            Kh = Idd * (2 * np.pi * sp.frequency_hz) ** 2
        else:
            raise InputError(f"hinge_dof {sp.name}: give hinge_frequency [Hz] or hinge_stiffness [N m/rad]",
                             field_name="hinge_frequency", hint="hinge_frequency 10.0")
        j = n + a
        Ma[:n, j] = Ma[j, :n] = Mqd
        Ma[j, j] = Idd
        Ka[j, j] = Kh
        Ca[j, j] = 2 * sp.zeta * np.sqrt(Kh * Idd)
        f_unc = np.sqrt(Kh / Idd) / (2 * np.pi)
        msg = (f"  hinge_dof {sp.name}: I_h {Idd:.4g} kg m^2, S_h {float((g * S).sum()):.4g} kg m, "
               f"K_h {Kh:.4g} N m/rad -> uncoupled hinge frequency {f_unc:.4g} Hz, zeta {sp.zeta:g}; "
               f"largest inertial coupling |M_q,delta| {np.abs(Mqd).max():.3g}")
        log(msg)
        info.append(dict(name=sp.name, I_h=Idd, S_h=float((g * S).sum()), K_h=Kh, f_hz=f_unc,
                         zeta=sp.zeta, M_qd=Mqd.tolist()))
        cols = col if cols is None else cols + col
    try:
        np.linalg.cholesky(Ma)
    except np.linalg.LinAlgError:
        raise InputError(_not_positive_definite(M, info), field_name="hinge_inertia") from None
    mesh.hinge_inertia = box                                       # for station_rows
    return Ma, Ka, Ca, cols, info


def station_rows(mesh, station, controls: bool = False):
    """(ncomp, nh) load at a cut per unit hinge acceleration ``delta''`` of each hinge degree of freedom of
    ``mesh`` (:func:`hinge_matrices`): the inertia of the control's own mass outboard of the cut, per box the
    force ``g S n`` at the hinge line and the couple ``g I (e_x x n)`` - the same loads whose work on the wing
    modes is ``-M_q,delta delta''``.  Zero rows for a monitor point (its set gives no boxes to sum over)
    and None without hinge degrees of freedom.  ``controls``: the same for the controls that are inputs, not degrees
    of freedom (``mesh.control_inertia``, :func:`flaap.launcher.ase_routes.control_inertia`), (ncomp, nc)."""
    from .loads import _cross_rows, station_boxes
    box = getattr(mesh, "control_inertia" if controls else "hinge_inertia", None)
    if not box:
        return None
    if getattr(station, "is_monitor", False):
        return np.zeros((len(station.components), len(box)))
    on = station_boxes(mesh, station)
    out = np.zeros((6, len(box)))
    ex_n = np.cross([1.0, 0.0, 0.0], mesh.normal)
    for a, b in enumerate(box):
        for xh, gS, gI in (b if controls else [b]):                # a control can have several surfaces (control links)
            F = (gS * on)[:, None] * mesh.normal
            p = np.array(mesh.force_point, float)
            p[:, 0] = xh
            out[:3, a] += F.sum(axis=0)
            out[3:, a] += (_cross_rows(p - station.point, F) + (gI * on)[:, None] * ex_n).sum(axis=0)
    return out[station._sel()]
