"""zona6 slender bodies and store fins (run_2026-12-14 fix_zona6_body).

* a closed slender spheroid in steady pitch: zero net normal force and the Munk moment 2 (k2 - k1) Vol q alpha
  (Lamb's apparent-mass coefficients), subsonic Mach included;
* unsteady consistency: Re Q(k -> 0) = Q(0) for a body with fins;
* a cruciform (X) fin set on a body lifts like the planar set (slender wing-body theory);
* the near-wake mesh check flags a canard tip vortex passing next to the fin collocation points (uniform span
  division) and is quiet when the fin box edge lies on that line (ZAERO AEFACT division of the F-16 AIM-9).
"""
import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.gaf import rigid_aero_modes
from flaap.aero.wake_check import near_wake_boxes, report_lines
from flaap.geometry import Surface, build_mesh


def _lamb(fr):
    e = np.sqrt(1.0 - 1.0 / fr ** 2)
    lg = np.log((1 + e) / (1 - e))
    a0 = 2 * (1 - e * e) / e ** 3 * (0.5 * lg - e)
    b0 = 1 / e ** 2 - (1 - e * e) / (2 * e ** 3) * lg
    return a0 / (2 - a0), b0 / (2 - b0)


@pytest.mark.parametrize("mach", [0.0, 0.5, 0.9])
def test_slender_spheroid_munk_moment(mach):
    fr, L = 20.0, 1.0
    R = L / (2 * fr)
    bp = z6.body_of_revolution("s", (0, 0, 0), L, R, 24, 12)
    bm = z6.rigid_body_modes(bp, 0.3, ("plunge", "pitch"))
    Q = z6.Zona6Model(None, None, bp, bm, mach, 1.0).solve(0.0, gust=False)[0].real
    k1, k2 = _lamb(fr)
    munk = 2 * (k2 - k1) * (4 / 3 * np.pi * R * R * L / 2)
    assert abs(Q[0, 1]) < 1e-6 * munk / L                  # closed body: no net normal force from pitch
    assert Q[1, 1] == pytest.approx(munk, rel=0.03)         # nose-up (destabilising) Munk moment
    assert abs(Q[0, 0]) < 1e-12 and abs(Q[1, 0]) < 1e-12    # steady plunge: no load


def _x_fins(r0, span, roll=45.0, nch=4, nsp=2):
    s = []
    for i, ang in enumerate(np.deg2rad([roll, roll + 90, roll + 180, roll + 270])):
        e = np.array([0.0, np.cos(ang), np.sin(ang)])
        s.append(Surface(f"f{i}", tuple(np.r_[1.0, 0, 0] + r0 * e), 0.20, tuple(np.r_[1.18, 0, 0] + (r0 + span) * e),
                         0.03, nchord=nch, nspan=nsp))
    return build_mesh(s, "none")


def _missile(nc=8):
    a, L = 0.0635, 2.0
    xs = np.r_[0.0, 0.09, 0.18, np.linspace(0.35, L, 10)]
    r = np.r_[0.0, 0.5 * a, a, np.full(10, a)]
    return z6.body_from_sections("m", xs, 0 * xs, 0 * xs, r, r, nc, cap=False), a


def _lift(mesh, bp, mach):
    md = rigid_aero_modes(mesh, 0.5, ("alpha",))
    bm = z6.rigid_body_modes(bp, 0.5, ("alpha",))
    zm = z6.Zona6Model(mesh, md, bp, bm, mach, 1.0)
    dcp, cpb = zm.solve_pressures(0.0, zm.normalwash(0.0))
    Lw = float((dcp[:, 0].real * mesh.area * mesh.normal[:, 2]).sum())
    Lb = float(((-cpb[:, 0].real * bp.area)[:, None] * bp.normal)[:, 2].sum())
    return Lw + Lb


def test_cruciform_fins_on_body_lift_like_planar():
    bp, a = _missile()
    span = 0.22
    x = _lift(_x_fins(a, span, 45.0), bp, 0.9)
    p = _lift(_x_fins(a, span, 0.0), bp, 0.9)
    assert x == pytest.approx(p, rel=0.03)
    # the body raises the lift of the fins (interference, slender theory (1 + a/s)^2 relative to the
    # exposed panels joined); the fin set with a hole and no body lifts less
    far = z6.body_of_revolution("far", (0, 100, 50), 0.1, 0.001, 4, 4)
    alone = _lift(_x_fins(a, span, 45.0), far, 0.9)
    assert 1.3 < x / alone < 2.6


def test_body_fins_gaf_k_to_zero():
    bp, a = _missile()
    mesh = _x_fins(a, 0.22)
    md = rigid_aero_modes(mesh, 0.5, ("plunge", "pitch"))
    bm = z6.rigid_body_modes(bp, 0.5, ("plunge", "pitch"))
    zm = z6.Zona6Model(mesh, md, bp, bm, 0.9, 1.0)
    Q0 = zm.solve(0.0, gust=False)[0]
    Qk = zm.solve(1e-3, gust=False)[0]
    assert np.abs(Qk.real - Q0.real).max() < 1e-4 * np.abs(Q0).max()


def _canard_fin(fin_spacing=None):
    a = 0.0635
    surfs = []
    for i, ang in enumerate(np.deg2rad([45, 135, 225, 315])):
        e = np.array([0.0, np.cos(ang), np.sin(ang)])
        surfs.append(Surface(f"can{i}", tuple(np.r_[0.28, 0, 0] + a * e), 0.2032,
                             tuple(np.r_[0.4578, 0, 0] + 0.2838 * e), 0.0254, nchord=4, nspan=2))
        fin = Surface(f"fin{i}", tuple(np.r_[2.2355, 0, 0] + a * e), 0.6096,
                      tuple(np.r_[2.4387, 0, 0] + 0.3258 * e), 0.4064, nchord=6, nspan=3)
        if fin_spacing is not None:
            fin.span_spacing = np.asarray(fin_spacing)
        surfs.append(fin)
    return build_mesh(surfs, "none")


def test_near_wake_check_flags_canard_tip_vortex_on_fins():
    hz = near_wake_boxes(_canard_fin())
    assert {(h["from"], h["to"]) for h in hz} == {(f"can{i}", f"fin{i}") for i in range(4)}
    assert min(h["min_ratio"] for h in hz) < 0.05
    assert report_lines(hz)[0].lstrip().startswith("notice")
    # ZAERO AEFACT 404: fin span edge at 83.97 % = the canard tip line -> nothing to report
    assert near_wake_boxes(_canard_fin([0.0, 0.419863, 0.839726, 1.0])) == []
    assert near_wake_boxes(build_mesh([Surface("w", (0, 0, 0), 1.0, (0, 2, 0), 1.0, nchord=4, nspan=4)])) == []


def _wing_on_cylinder(r=0.4, s=1.0, AR=0.6, aft=30.0, nth=8, tail=None, closed=False):
    """Slender delta wing (exposed panels, aspect ratio AR when joined) at the side of a cylinder, half model,
    with its carry-through boxes; optional tail wing behind the body end."""
    c = 4 * (s - r) / AR
    x0 = 10 * r
    L = x0 + c + aft
    surfs = [Surface("w", (x0, r, 0), c, (x0 + 0.98 * c, s, 0), 0.02 * c, nchord=8, nspan=6),
             Surface("w_carry", (x0, 0, 0), c, (x0, r, 0), c, nchord=8, nspan=4)]
    if tail is not None:
        surfs.append(Surface("t", (L + 0.2, 0, tail), 0.3, (L + 0.2, 0.5, tail), 0.3, nchord=3, nspan=5))
    mesh = build_mesh(surfs, "symmetric")
    Ln = 8 * r
    xs = np.r_[Ln * (1 - np.cos(np.linspace(0, np.pi / 2, 10))), np.linspace(Ln, x0 + c, 20)[1:]]
    if closed:
        t = np.linspace(0, np.pi / 2, 10)[1:]
        xs = np.r_[xs, np.linspace(x0 + c, L - Ln, 10)[1:], L - Ln + Ln * np.sin(t)]
    else:
        xs = np.r_[xs, np.linspace(x0 + c, L, 30)[1:]]
    rr = np.where(xs < Ln, r * np.sqrt(np.maximum(1 - ((xs - Ln) / Ln) ** 2, 0)), r)
    if closed:
        rr[-9:] = r * np.cos(t)
    bp = z6.body_from_sections("b", xs, 0 * xs, 0 * xs, rr, rr, nth, half=True, cap=False)
    bp.symmetry = "symmetric"
    return mesh, bp, c


def test_wing_body_lift_slender_theory():
    """Wing lift plus body lift of a wing on a long cylinder = (1 + r/s)^2 times the joined exposed panels."""
    r, s = 0.4, 1.0
    mesh, bp, c = _wing_on_cylinder(r, s)
    inside = z6.inside_body(mesh.center, bp)
    q = z6.wing_body_alpha(mesh, bp, 0.0, 0.0, inside)
    b = z6.wing_body_alpha(None, bp, 0.0, 0.0)
    f = -(q["cp_body"] - b["cp_body"]) * bp.area * bp.normal[:, 2]
    keep = bp.ring < bp.ring.max() if bp.ring is not None else bp.centroid[:, 0] < bp.centroid[:, 0].max() - 1e-6
    total = q["L_wing"] + f[keep].sum()                       # without the last ring: edge of the open base
    alone = build_mesh([Surface("w", (0, 0, 0), c, (0.98 * c, s - r, 0), 0.02 * c, nchord=8, nspan=6)], "symmetric")
    from flaap.aero.gaf import AeroModel
    cp = np.real(AeroModel(alone, rigid_aero_modes(alone, 0.0, ("alpha",)), 0.0, 1.0).table([0.0], gust=False).cp[0][:, 0])
    assert total / float((cp * alone.area).sum()) == pytest.approx((1 + r / s) ** 2, rel=0.03)


def test_carry_through_continues_root_circulation_and_tail_downwash():
    """A closed body sheds no vortices: the circulation of the root strip continues through the body, and the
    downwash at a tail behind the body is close to that of the same wing carried straight through without a body."""
    mesh, bp, _ = _wing_on_cylinder(0.2, 1.0, 3.0, aft=2.0, tail=0.3, closed=True)
    inside = z6.inside_body(mesh.center, bp)
    links = z6.carry_through_links(mesh, inside)
    assert inside.sum() == 32 and len(links) == 32
    dcp = z6.wing_body_alpha(mesh, bp, 0.0, 0.0, inside)["dcp"]
    gam = {}
    for _, i in mesh.strips():
        gam.setdefault(int(mesh.surface_id[i[0]]), []).append(float((dcp[i] * mesh.chord[i]).sum()))
    assert np.allclose(gam[1], gam[0][0], rtol=1e-9)

    from flaap.aero.vlm import induced_velocity_matrix
    tail = mesh.surface_id == 2
    w = induced_velocity_matrix(mesh, mesh.colloc[tail], 0.0)[:, ~tail, 2]
    eps = -(w @ dcp[~tail]).mean()
    md = rigid_aero_modes(mesh, 0.0, ("alpha",))
    from flaap.aero.gaf import AeroModel
    d0 = np.real(AeroModel(mesh, md, 0.0, 1.0).table([0.0], gust=False).cp[0][:, 0])
    eps0 = -(w @ d0[~tail]).mean()
    assert eps == pytest.approx(eps0, rel=0.15)


def test_carry_through_links_full_span():
    """Wing straight through a body of a full model: linear between the two sides."""
    mesh = build_mesh([Surface("w", (0, -2, 0), 1.0, (0, 2, 0), 1.0, nchord=2, nspan=8)], "none")
    inside = np.abs(mesh.center[:, 1]) < 1.0
    links = z6.carry_through_links(mesh, inside)
    assert len(links) == int(inside.sum())
    for i, d in links.items():
        assert sum(w for _, w in d) == pytest.approx(1.0)
        y = sum(w * mesh.center[j, 1] for j, w in d)
        assert y == pytest.approx(mesh.center[i, 1])
        assert all(mesh.chord_index[j] == mesh.chord_index[i] for j, _ in d)
