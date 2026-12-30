"""Slender-body theory bodies (config ``body_method slender``, flaap/aero/slender_body.py).

* a pointed cone with a cylinder behind it: C_N,alpha = 2 per base area (Munk), the lift is on the nose and the cylinder
  carries none, x_cp = x_base - V_nose / S_base;
* rigid pitch: the quasi-steady moment of the same body, and the k -> 0 limit of the unsteady forces;
* the unsteady generalized forces against an independent fine quadrature of f/q = -2 (i k/b + d/dx)[S W];
* an elliptic section uses the apparent mass of its width (pi r_y^2 for a vertical motion);
* wing boxes and slender body do not interact: Q(wing + body) = Q(DLM wing alone) + Q(body alone);
* the default is unchanged: no ``body_method`` (or ``zona6``) builds the zona6 model, ``slender`` the slender one;
  the key is checked by the preflight.
"""
import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.gaf import AeroModel, rigid_aero_modes
from flaap.aero.slender_body import SlenderZona6Model
from flaap.geometry import Surface, build_mesh

L, R, LN, X0 = 3.0, 0.25, 0.4, -1.0          # body length, radius, nose cone length, nose x
SB = np.pi * R * R


def _stations():
    """Section stations (x from the nose, r): the cone end is a station, so the body is a true cone + cylinder."""
    x = np.r_[np.linspace(0.0, LN, 21), np.linspace(LN, L, 40)[1:]]
    return np.c_[x, np.minimum(x / LN, 1.0) * R]


def _cone_cylinder(half=False, nc=8):
    return z6.body_from_table("b", (X0, 0.0, 0.0), "circle", _stations(), L, 0, nc, half)


def _model(bp, xref=0.5, mach=0.8, kinds=("plunge", "pitch", "alpha")):
    bm = z6.rigid_body_modes(bp, xref, kinds)
    return SlenderZona6Model(None, None, bp, bm, mach, 1.0)


def _quad(wu, xref, n=8000):
    """Independent SBT of the rigid modes (plunge h = 1, pitch h = -(x - xref)) of the whole body: Q (2 x 2)."""
    x = np.linspace(X0, X0 + L, n + 1)
    S = np.pi * np.interp(x - X0, [0, LN, L], [0, R, R]) ** 2
    h = np.stack([np.ones_like(x), -(x - xref)])
    W = np.stack([np.zeros_like(x), -np.ones_like(x)]) + 1j * wu * h
    SW = S[None] * W
    f = -2.0 * (1j * wu * SW + np.gradient(SW, x, axis=1))
    return np.array([[np.trapezoid(h[i] * f[j], x) for j in range(2)] for i in range(2)]), x, f


@pytest.mark.parametrize("half", [False, True])
def test_cone_cylinder_munk_normal_force(half):
    bp = _cone_cylinder(half)
    zm = _model(bp, kinds=("alpha",))
    Q, _, _, _, cpb = zm.solve(0.0, gust=False)
    fac = 2.0 if half else 1.0
    Fz = fac * float((-cpb[:, 0].real * bp.area * bp.normal[:, 2]).sum())      # panel pressure carries the strip force
    assert Fz == pytest.approx(2.0 * SB, rel=1e-6)                             # C_N,alpha = 2 per base area
    # the lift is on the nose cone, the cylinder behind it has none (rings are the strips)
    ring = bp.ring
    fz = -cpb[:, 0].real * bp.area * bp.normal[:, 2]
    xhi = np.array([bp.corners[ring == i][:, :, 0].max() for i in range(ring.max() + 1)])
    fr = np.array([fz[ring == i].sum() for i in range(ring.max() + 1)])
    assert abs(fr[xhi > X0 + LN + 1e-9].sum()) < 1e-9 * SB
    assert fr[xhi <= X0 + LN + 1e-9].sum() * fac == pytest.approx(2.0 * SB, rel=1e-6)
    # Mach number does not enter the slender-body force
    zm2 = _model(bp, mach=0.0, kinds=("alpha",))
    assert zm2.solve(0.0, gust=False)[4] == pytest.approx(cpb)


def test_cone_cylinder_centre_of_pressure_and_pitch_moment():
    xref = 0.5
    bp = _cone_cylinder(False)
    Q = _model(bp, xref).solve(0.0, gust=False)[0].real                          # modes: plunge, pitch, alpha
    xb = X0 + LN
    # nose-up moment about xref of an incidence: M = -N (x_cp - xref), x_cp = x_b - V_nose / S_b = x_b - LN / 3
    x_cp = xb - LN / 3.0
    assert Q[0, 1] == pytest.approx(2.0 * SB, rel=1e-3)                          # plunge force of pitch = N
    assert Q[1, 1] == pytest.approx(-2.0 * SB * (x_cp - xref), rel=2e-3)         # quasi-steady pitching moment
    assert abs(Q[0, 0]) < 1e-12 and abs(Q[1, 0]) < 1e-12                         # steady plunge: no load


def test_k_to_zero_limit_and_quadrature():
    xref = 0.5
    bp = _cone_cylinder(False)
    zm = _model(bp, xref, kinds=("plunge", "pitch"))
    Q0 = zm.solve(0.0, gust=False)[0]
    Qs = zm.solve(1e-4, gust=False)[0]
    assert np.abs(Qs.real - Q0.real).max() < 1e-4 * np.abs(Q0).max()            # Re Q(k -> 0) = Q(0)
    assert np.abs(Qs.imag).max() < 1e-3 * np.abs(Q0).max() * 10                  # Im Q ~ k
    for k in (0.1, 0.5, 1.0):
        Qn = zm.solve(k, gust=False)[0]
        Qq = _quad(k / 1.0, xref)[0]
        assert np.abs(Qn - Qq).max() < 0.02 * np.abs(Qq).max(), k


def test_elliptic_section_uses_its_width():
    xs = np.linspace(0.0, 2.0, 17)
    ry, rz = 0.4, 0.2
    r_y, r_z = np.minimum(xs / 0.5, 1.0) * ry, np.minimum(xs / 0.5, 1.0) * rz
    bp = z6.body_from_sections("e", xs, 0 * xs, 0 * xs, r_y, r_z, 16)
    bm = z6.rigid_body_modes(bp, 0.0, ("alpha",))
    zm = SlenderZona6Model(None, None, bp, bm, 0.5, 1.0)
    cpb = zm.solve(0.0, gust=False)[4]
    Fz = float((-cpb[:, 0].real * bp.area * bp.normal[:, 2]).sum())
    assert Fz == pytest.approx(2.0 * np.pi * ry * ry, rel=1e-6)                  # vertical flow: S = pi r_y^2


def test_wing_and_slender_body_do_not_interact():
    bp = _cone_cylinder(False)
    mesh = build_mesh([Surface("w", (0.6, 0.3, 0.0), 0.5, (0.6, 1.3, 0.0), 0.3, nchord=3, nspan=4)], "none")
    xref = 0.5
    md = rigid_aero_modes(mesh, xref, ("plunge", "pitch"))
    bm = z6.rigid_body_modes(bp, xref, ("plunge", "pitch"))
    mach = 0.6
    both = SlenderZona6Model(mesh, md, bp, bm, mach, 1.0)
    alone = AeroModel(mesh, md, mach, 1.0)
    body = SlenderZona6Model(None, None, bp, bm, mach, 1.0)
    for k in (0.0, 0.4):
        Qb = both.solve(k, gust=False)[0]
        Qw = alone.solve(k, gust=False)[0]
        assert Qb == pytest.approx(Qw + body.solve(k, gust=False)[0], rel=1e-9, abs=1e-12)


def test_gust_column_is_the_convected_slender_force():
    bp = _cone_cylinder(False)
    zm = _model(bp, kinds=("plunge", "pitch"))
    k = 0.7
    Qg = zm.solve(k, gust=True)[1]                                               # per unit gust velocity / U
    x = np.linspace(X0, X0 + L, 8001)
    S = np.pi * np.interp(x - X0, [0, LN, L], [0, R, R]) ** 2
    f = 2.0 * np.gradient(S, x) * np.exp(-1j * k * (x - zm.x_gust0))             # -2 S' W, W = -exp(-i k (x - x0))
    ref = np.array([np.trapezoid(h * f, x) for h in (np.ones_like(x), -(x - 0.5))])
    assert np.abs(Qg - ref).max() < 0.03 * np.abs(ref).max()


# ---------------------------------------------------------------- default unchanged / keys
def _stub_case(values):
    from types import SimpleNamespace
    bp = _cone_cylinder(False, nc=6)
    bm = z6.rigid_body_modes(bp, 0.5, ("plunge", "pitch"))
    return SimpleNamespace(values=values, mesh=SimpleNamespace(n=0), modes=SimpleNamespace(h_c=np.zeros((0, 2))),
                           mach=0.5, bref=1.0,
                           extra={"zona6": {"bodies": bp, "body_modes": bm, "interior": np.zeros(0, bool)}})


def test_default_is_zona6():
    from flaap.launcher.runner import zona6_model
    for values in ({}, {"body_method": "zona6"}):
        zm = zona6_model(_stub_case(values))
        assert type(zm) is z6.Zona6Model
    assert isinstance(zona6_model(_stub_case({"body_method": "slender"})), SlenderZona6Model)


def test_body_method_key_is_checked_by_the_preflight():
    from flaap.launcher import parse_text, resolve
    base = "model flutter\nmode gaf\nstructure goland\naero_method zona6\nbody1 fus, -3, 0, 0, 9, 0.6, ogive\n"
    _, rep = resolve(parse_text(base + "body_method slender\n"))
    assert not [d for d in rep.diagnostics if d.field in ("body_method",) and d.severity.name == "ERROR"]
    _, rep = resolve(parse_text(base + "body_method potato\n"))
    assert any(d.code == "CFG-VALUE-001" and d.field == "body_method" for d in rep.diagnostics)
    _, rep = resolve(parse_text("model flutter\nmode gaf\nstructure goland\naero_method dlm\nbody_method slender\n"))
    assert any(d.code == "CFG-KEY-003" and d.field == "body_method" for d in rep.diagnostics)


def test_slender_run_end_to_end_differs_from_zona6_and_default_is_unchanged(tmp_path):
    from flaap.launcher import run_config
    cfg = ("model flutter\nmode gaf\nstructure goland\nsymmetry symmetric\nnmodes 2\nmach 0.5\nnchord 3\nnspan 4\n"
           "aero_method zona6\nbody1 fus, -3, 0, 0, 9, 0.6, ogive\nbody_n_axial 8\nbody_n_circ 8\n"
           "k_list 0.01, 0.2\ndensity 1.225\nvelocity 100\nplots false\n")
    out = {}
    for name, extra in (("default", ""), ("zona6", "body_method zona6\n"), ("slender", "body_method slender\n")):
        p = tmp_path / f"{name}.txt"
        p.write_text(cfg + extra + f"output_dir {tmp_path / name}\n", encoding="utf8")
        res = run_config(str(p), verbose=False)
        assert res["status"] == "ok", res
        out[name] = res
    res = {n: (tmp_path / n / "results.txt").read_text(encoding="utf8") for n in out}
    assert "summary.body_method" in res["slender"] and "summary.body_method" not in res["default"]
    gaf = {n: (tmp_path / n / "gaf_table.txt").read_text(encoding="utf8") for n in out}
    assert gaf["default"] == gaf["zona6"]                     # default unchanged
    assert gaf["slender"] != gaf["zona6"]
