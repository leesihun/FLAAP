"""Box-mesh adequacy checks of the doublet-lattice family (DLM, zona6 lifting surfaces).

Rules (all in FLAAP's reduced frequency k = omega b / U):

* chordwise box length.  A harmonic motion at k convects a pressure wave of wavelength
  ``lambda = 2 pi U / omega = 2 pi b / k`` along x.  The DLM puts one doublet line per box, so the
  chordwise box length must resolve the shortest wave, ``lambda_min = 2 pi b / kmax``:
  ``dx <= DX_FRACTION * lambda_min`` with DX_FRACTION = 0.08 (12.5 boxes per wavelength).  Above
  ``DX_WARN`` times that limit (fewer than about 8 boxes per wavelength) it is a warning, between the limit
  and DX_WARN times it a notice.  The nchord quoted scales the surface's nchord by dx / limit.
* box aspect ratio (spanwise width / chord of a box): above AR_NOTICE a notice, above AR_WARN a warning.
* moments at high k: the chordwise convergence of the pitching-moment / torsion GAFs is slower than that of
  lift.  FLAAP's own check (DLM, AR 40 rectangular wing, centre strip, k = 1, b = c/2, moment about c/4 of a
  plunge): Mh = -1.387 / -1.475 / -1.499 for nchord 5 / 10 / 20 (2-D Theodorsen -1.571), so with
  kmax >= K_MOMENT and nchord < NCHORD_MOMENT a notice recommends nchord >= 10.  A surface that breaks
  both rules gets ONE CFG-MESH-001 message with the larger nchord (CFG-MESH-003 only when the moment rule
  alone is broken).
* collocation point of one surface on the edge line of an upstream box of another coplanar surface
  (:func:`edge_line_hits`, CFG-MESH-004): singular kernel, finite part taken in ``dlm._moments``.
"""
from __future__ import annotations

import math

import numpy as np

DX_FRACTION = 0.08
DX_WARN = 1.5
AR_NOTICE = 4.0
AR_WARN = 8.0
NCHORD_MOMENT = 10
K_MOMENT = 0.5


EDGE_NEAR = 0.05      # receiver closer than EDGE_NEAR * e to a sending strip's edge line (CFG-MESH-004)


def edge_line_hits(mesh, near: float = EDGE_NEAR):
    """Collocation points of one surface on (or within ``near`` box half-widths of) the edge line of a box of
    another surface, downstream of that box's doublet line: there the DLM kernel is singular (the discrete
    trailing vortex of the strip edge passes through the point; dlm._moments takes the finite part).
    Returns [(receiver surface, sender surface, number of points, smallest distance / e)]."""
    names = [sf.name or f"surface{i + 1}" for i, sf in enumerate(mesh.surfaces)]
    mid = 0.5 * (mesh.A + mesh.B)
    cg, sg = np.cos(mesh.gamma), np.sin(mesh.gamma)
    out = []
    for si in range(len(mesh.surfaces)):
        snd = np.nonzero(mesh.surface_id == si)[0]
        rec = np.nonzero(mesh.surface_id != si)[0]
        if snd.size == 0 or rec.size == 0:
            continue
        e = mesh.e[snd][None, :]
        hit_any = np.zeros(rec.size, bool)
        dmin = np.full(rec.size, np.inf)
        step = max(1, 2_000_000 // snd.size)                              # receivers per block (memory bound)
        for j0 in range(0, rec.size, step):
            r = rec[j0:j0 + step]
            d = mesh.colloc[r][:, None, :] - mid[snd][None, :, :]
            ybar = d[..., 1] * cg[snd] + d[..., 2] * sg[snd]
            zbar = -d[..., 1] * sg[snd] + d[..., 2] * cg[snd]
            dist = np.hypot(np.abs(ybar) - e, zbar) / e                   # distance to the nearer edge line
            x_edge = mid[snd, 0][None, :] + np.sign(ybar) * e * mesh.tan_sweep[snd][None, :]
            hit = (dist < near) & (mesh.colloc[r, 0][:, None] > x_edge)
            hit_any[j0:j0 + r.size] = np.any(hit, axis=1)
            dmin[j0:j0 + r.size] = np.where(hit, dist, np.inf).min(axis=1)
        for ri in np.unique(mesh.surface_id[rec[hit_any]]):
            sel = (mesh.surface_id[rec] == ri) & hit_any
            out.append((names[int(ri)], names[si], int(sel.sum()), float(dmin[sel].min())))
    return out


def dlm_mesh_checks(mesh, kmax: float | None, bref: float):
    """[(level, code, message, surface name)] for the boxes of ``mesh`` (one entry per surface and code).
    ``level`` is 'warning' or 'notice'.  ``kmax`` None (steady analysis) checks the aspect ratio only."""
    out = []
    lam = 2.0 * math.pi * bref / kmax if kmax and kmax > 0 else None
    for i, sf in enumerate(mesh.surfaces):
        sel = mesh.surface_id == i
        if not np.any(sel):
            continue
        name = sf.name or f"surface{i + 1}"
        dx = float(np.max(np.abs(mesh.chord[sel])))
        nch = int(getattr(sf, "nchord", 0) or 0)
        moment = bool(kmax and kmax >= K_MOMENT and 0 < nch < NCHORD_MOMENT)
        wave = None
        if lam is not None:
            lim = DX_FRACTION * lam
            if dx > lim:
                wave = (lim, max(nch + 1, int(math.ceil(nch * dx / lim))) if nch else None)
        if wave is not None:
            # one recommendation per surface: the larger of the wavelength rule and the moment rule, said once
            lim, need = wave
            if moment:
                need = max(need or 0, NCHORD_MOMENT)
            out.append(("warning" if dx > DX_WARN * lim else "notice", "CFG-MESH-001",
                        f"surface {name}: nchord {nch or '?'} is too coarse for kmax {kmax:g}: the boxes are {dx:.4g} m "
                        f"long, {lam / dx:.1f} per shortest wavelength (12.5 needed, box length limit {lim:.4g} m at "
                        f"bref {bref:.4g} m)" + (", and the pitching-moment / torsion GAFs converge slowly at this "
                                                  "k" if moment else "")
                        + (f". Set nchord >= {need}" if need else ""), name))
        elif moment:
            out.append(("notice", "CFG-MESH-003",
                        f"surface {name}: nchord {nch} is too coarse for kmax {kmax:g}: the pitching-moment / "
                        f"torsion GAFs converge slowly in nchord at high k (DLM check at k = 1: moment -1.387 / "
                        f"-1.475 / -1.499 for nchord 5 / 10 / 20). Set nchord >= {NCHORD_MOMENT}", name))
        ar = 2.0 * mesh.e[sel] / np.maximum(np.abs(mesh.chord[sel]), 1e-300)
        amax = float(np.max(ar))
        if amax > AR_NOTICE:
            nsp = int(getattr(sf, "nspan", 0) or 0)
            need = int(math.ceil(nsp * amax / AR_NOTICE)) if nsp else None
            out.append(("warning" if amax > AR_WARN else "notice", "CFG-MESH-002",
                        f"surface {name}: box aspect ratio (width / chord) up to {amax:.3g} > {AR_NOTICE:g}"
                        + (f"; nspan >= {need} (or fewer chordwise boxes) brings it to {AR_NOTICE:g}" if need else ""),
                        name))
    for rname, sname, n, dmin in edge_line_hits(mesh):
        out.append(("warning", "CFG-MESH-004",
                    f"surface {rname}: {n} collocation point(s) lie on (within {EDGE_NEAR:g} box half-widths, "
                    f"closest {dmin:.2g}) an edge line of a box of surface {sname} upstream: the doublet-lattice "
                    "kernel is singular there (a discrete trailing vortex passes through the point); FLAAP uses "
                    "the finite part but the GAFs depend on this alignment.  Move "
                    f"{rname}'s strip centres off {sname}'s box edge lines (e.g. the same spanwise box stations "
                    "on both surfaces, so that the strip centres match) or offset the surface height", rname))
    return out
