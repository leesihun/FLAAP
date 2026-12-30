"""Structural, internal-only MONPNT3 and rigid-fit MONDSP1. Work in basic axes then rotate to CD."""
from __future__ import annotations

import csv
import numpy as np
from .nastran_monitors import _node_T6, read_monitor_cards, resolve_component


def _components(digits):
    if not digits or not set(digits) <= set("123456") or len(set(digits)) != len(digits):
        raise ValueError(f"invalid component selection {digits!r}")
    return np.array([int(c)-1 for c in digits])


def recover(fe, deck, U, length_scale=1., mass_scale=1.):
    """U has shape (6*ngrid, nsample) in original deck units, basic axes.

    Returns element-on-grid forces -Ke u, moments about the monitor point in
    SI units and rigid-fit translations (m) and small rotations (rad).
    """
    U = np.asarray(U, float)
    if U.ndim != 2 or U.shape[0] != 6*len(fe.nodes) or not np.isfinite(U).all():
        raise ValueError("expected finite six-component grid displacements")
    lut = {int(g): i for i,g in enumerate(fe.node_ids)}
    outputs = {}
    frames = deck.frames or {}
    for c in deck.cuts + deck.displacements:
        point = np.array(c["xyz"]) if not c["cp"] else frames[c["cp"]].to_basic(c["xyz"])
        axes = np.eye(3) if not c["cd"] else frames[c["cd"]].axes_at(point)
        select = _components(c["axes"])
        if "elements" in c:
            selected = {lut[g] for g in deck.sets[c["grids"]]}
            eids = set(deck.sets[c["elements"]])
            if not eids or not selected or not eids.issubset(fe.recovery):
                raise ValueError(f"{c['name']}: empty or unsupported element/grid set")
            value = np.zeros((6,U.shape[1]))
            count = 0
            for eid in sorted(eids):
                dofs, K = fe.recovery[eid]
                at = dofs.reshape(-1,6)[:,0]//6
                use = np.isin(at, list(selected))
                if use.any():
                    count += use.sum()
                    nodal = -(K @ U[dofs]).reshape(len(at),6,-1)[use]
                    value += _node_T6(fe.nodes[at[use]],point) @ nodal.reshape(-1,U.shape[1])
            if not count:
                raise ValueError(f"{c['name']}: no element touches the grid set")
            value[:3] *= mass_scale*length_scale
            value[3:] *= mass_scale*length_scale**2
            names = ("Fx_N","Fy_N","Fz_N","Mx_Nm","My_Nm","Mz_Nm")
        else:
            parts = resolve_component(deck,c["comp"])
            if not parts or any(kind != "SET1" for kind,_ in parts):
                raise ValueError("MONDSP1 needs a structural SET1 component")
            ids = sorted({g for _,sets in parts for sid in sets for g in deck.sets[sid]})
            if not ids or any(fe.deck.cd.get(g,0) for g in ids):
                raise ValueError("MONDSP1 requires independent grids in basic axes")
            at = np.array([lut[g] for g in ids])
            use = _components(c["dof"])
            rigid = _node_T6(fe.nodes[at], point).T.reshape(-1,6,6)[:,use].reshape(-1,6)
            inv = np.linalg.pinv(rigid, rcond=1.e-11)
            rotation = np.kron(np.eye(2),axes)
            if np.linalg.norm((rotation @ (inv @ rigid - np.eye(6)))[select]) > 1e-7:
                raise ValueError(f"{c['name']}: insufficient independent grid motion")
            value = inv @ U[(6*at[:,None]+use).ravel()]
            value[:3] *= length_scale
            names = ("ux_m","uy_m","uz_m","rx_rad","ry_rad","rz_rad")
        value = np.kron(np.eye(2),axes) @ value
        for j in select:
            key = f"{c['name']}.{names[j]}"
            if key in outputs:
                raise ValueError(f"duplicate output {key}")
            outputs[key] = value[j]
    return outputs


def write_structural(out, case, label, eta=None, time=None, response=None):
    """Use the full FE modal basis before spline node selection or display rescaling."""
    fe = case.extra.get("nastran_fe")
    if fe is None or not any(k in fe.deck.skipped for k in ("MONPNT3","MONDSP1")):
        return
    v = case.values
    if str(v.get("monitor_points","auto")).lower() in ("off","none","false","no","0"):
        return
    from ..loads_net import nodal_mass_model
    from ..notices import warn
    cards = read_monitor_cards(fe.deck.path)
    if not (cards.cuts or cards.displacements):
        return
    nm, why = nodal_mass_model(case)
    if nm is None:
        raise ValueError(f"structural monitors require the full FE basis: {why}")
    ns = nm.Phi.shape[1]
    if response is not None:
        idx = [response.labels.index("eta:"+n) for n in case.names[:ns]]
        eta, time = response.y[:,idx], response.t
    if eta is None:
        eta = np.eye(ns)
    eta = np.atleast_2d(eta)[:, :ns]
    ls = float(v.get("length_scale",1.))
    unit = np.tile([ls,ls,ls,1.,1.,1.],len(fe.nodes))
    # Recover on the basis first to bound memory for long time histories.
    basis = np.asarray(nm._to0(nm.Phi)) / unit[:,None]
    import dataclasses
    columns = {}
    for key in ("cuts","displacements"):
        for card in getattr(cards,key):
            single = dataclasses.replace(cards,cuts=[],displacements=[])
            getattr(single,key).append(card)
            try:
                rows = recover(fe,single,basis,ls,float(v.get("mass_scale",1.)))
                if columns.keys() & rows.keys():
                    raise ValueError("duplicate monitor name")
                columns.update(rows)
            except (ValueError,KeyError) as exc:
                warn(f"Structural monitor {card['name']} unavailable: {exc}")
    if columns:
        filename = f"structural_{label}.csv"
        x = np.arange(1,len(eta)+1) if time is None else time
        with (out.dir/filename).open("w",newline="",encoding="utf8") as f:
            w = csv.writer(f)
            w.writerow(["sample" if time is None else "time_s",*columns])
            w.writerows(zip(x,*(eta @ z for z in columns.values())))
        out.file(filename,"data","Internal elastic cut loads and structural displacements")
        out.summary["structural_"+label] = filename
