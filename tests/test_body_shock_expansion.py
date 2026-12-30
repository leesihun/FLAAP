"""Thickness of supersonic bodies (``body_thickness shock_expansion``) and a fin in the plane of a half model.

Reference: C. A. Syvertson and D. H. Dennis, NACA TN 3527 (1955), Table I (p. 35, 36: dCN/dalpha on the base area) and
Table II (p. 37: centre of pressure from the nose in diameters), cylinder lengths 0, 2, 4, 6, 8, 10 diameters."""
import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.body_shock_expansion import ShockExpansionBody
from flaap.aero.gaf import rigid_aero_modes
from flaap.aero.sonic_panel import sonic_mesh
from flaap.aero.supersonic_body import SupersonicBodyModel
from flaap.aero.supersonic_panel import panel_mesh
from flaap.geometry import Surface, build_mesh

FA = (0, 2, 4, 6, 8, 10)
NO = np.nan                                                          # no test at this length
# (nose length, Mach): second-order shock-expansion method of the report, experiment
SLOPE = {(7, 3.0): ((1.91, 2.47, 2.70, 2.80, 2.84, 2.86), (1.97, 2.52, 2.69, 2.78, NO, 2.84)),
         (7, 6.28): ((1.88, 2.38, 2.69, 2.89, 3.00, 3.08), (1.92, 2.31, 2.58, 2.81, NO, 2.99)),
         (5, 4.24): ((1.87, 2.54, 2.91, 3.11, 3.22, 3.27), (1.82, 2.46, 2.84, 3.01, NO, 3.21)),
         (3, 3.0): ((1.83, 2.74, 3.13, 3.29, 3.36, 3.40), (1.86, 2.72, 3.15, 3.25, NO, 3.37)),
         (3, 6.28): ((1.88, 2.53, 2.95, 3.22, 3.40, 3.52), (1.88, 2.58, 2.87, 3.19, NO, 3.37))}
CENTRE = {(7, 3.0): ((4.67, 5.39, 5.78, 5.99, 6.11, 6.17), (4.75, 5.56, 5.63, 5.85, NO, 6.32)),
          (5, 3.0): ((3.33, 4.02, 4.43, 4.66, 4.79, 4.86), (3.35, 4.04, 4.46, 4.53, NO, 4.88)),
          (3, 6.28): ((2.00, 2.49, 2.98, 3.40, 3.75, 3.98), (2.03, 2.52, 3.16, 3.50, NO, 3.77))}
AREA = np.pi * 0.25                                                  # base of diameter 1


def _cone(fn, fa):
    return (np.array([0.0, fn, fn + fa]), np.array([0.0, 0.5, 0.5])) if fa else (np.array([0.0, fn]), np.array([0.0, 0.5]))


@pytest.mark.parametrize("fn, M", list(SLOPE))
def test_lift_slope_of_cone_cylinders(fn, M):
    got = np.array([ShockExpansionBody(*_cone(fn, fa), M).lift_slope()[0] for fa in FA])
    method, test = map(np.array, SLOPE[fn, M])
    # the 4.1 deg cone: the load behind the corner is that of the report, its decay is slower (module docstring)
    assert np.abs(got - method).max() < (0.16 if fn == 7 else 0.07)
    on = np.isfinite(test)
    assert np.abs(got - test)[on].max() < (0.25 if fn == 7 else 0.2)


# tangent ogives, same table (p. 36): ten-step solution of the report, experiment
OGIVE = {(7, 6.28): ((2.35, 2.73, 2.95, 3.09, 3.17, 3.21), (2.23, 2.58, 2.83, 2.96, NO, 3.24)),
         (5, 4.24): ((2.30, 2.80, 3.06, 3.19, 3.25, 3.28), (2.35, 2.76, 2.96, 3.01, NO, 3.18)),
         (3, 3.0): ((2.19, 2.87, 3.13, 3.23, 3.27, 3.28), (2.28, 2.98, 3.25, 3.20, NO, 3.32)),
         (3, 6.28): ((1.79, 2.32, 2.58, 2.70, 2.77, 2.80), (1.83, 2.44, 2.61, 2.67, NO, 2.90))}


def _ogive(fn, fa, n=60):
    R = fn * fn + 0.25
    x = np.linspace(0, fn, n + 1)
    r = np.sqrt(R * R - (fn - x) ** 2) - (R - 0.5)
    r[0] = 0.0
    return (np.r_[x, fn + fa], np.r_[r, 0.5]) if fa else (x, r)


@pytest.mark.parametrize("fn, M", list(OGIVE))
def test_lift_slope_of_ogive_cylinders(fn, M):
    got = np.array([ShockExpansionBody(*_ogive(fn, fa), M).lift_slope(AREA)[0] for fa in FA])
    method, test = map(np.array, OGIVE[fn, M])
    assert np.abs(got - method).max() < 0.08
    on = np.isfinite(test)
    assert np.abs(got - test)[on].max() < 0.2


def test_stations_next_to_the_grid_of_the_method():
    # stations that meet the internal grid but for rounding made frustums of 1e-16 length with any slope (and a new nose)
    slopes = []
    for eps in (0.0, 1e-15, -1e-15, 1e-9):
        x, r = _ogive(3, 6)
        x[1:-2] += eps
        b = ShockExpansionBody(x, r, 6.28)
        assert b.changed == ""
        assert b.dx.min() > 1e-6
        slopes.append(b.lift_slope(AREA)[0])
    assert np.ptp(slopes) < 1e-3


@pytest.mark.parametrize("fn, M", list(CENTRE))
def test_centre_of_pressure_of_cone_cylinders(fn, M):
    got = np.array([ShockExpansionBody(*_cone(fn, fa), M).lift_slope()[1] for fa in FA])
    method, test = map(np.array, CENTRE[fn, M])
    assert np.abs(got - method).max() < 0.15
    on = np.isfinite(test)
    assert np.abs(got - test)[on].max() < 0.35


def _alone(fn, fa, M, sym="none", kind="circle", n=40, comp="alpha"):
    half = sym != "none"
    L = fn + fa
    x = np.unique(np.r_[np.linspace(0, L, n + 1), fn])
    r = np.interp(x, [0, fn, L], [0, 0.5, 0.5])
    sec = np.c_[x, r] if kind == "circle" else np.c_[x, 0 * x, 0 * x, r, 0.6 * r]
    bp = z6.body_from_table("b", (0, 0, 0), kind, sec, L, 0, 6 if half else 12, half)
    bp.symmetry = sym
    return SupersonicBodyModel(None, None, bp, z6.rigid_body_modes(bp, 0.0, (comp,)), M, 1.0)


@pytest.mark.parametrize("sym, comp, c, fac", [("none", "alpha", 2, 1.0), ("symmetric", "alpha", 2, 0.5),
                                               ("none", "beta", 1, 1.0), ("antisymmetric", "beta", 1, 0.5)])
def test_body_of_the_model_has_the_lift_of_the_method(sym, comp, c, fac):
    fn, fa, M = 3, 6, 3.0
    m = _alone(fn, fa, M, sym, comp=comp)
    before = m._solve(0.0, False)[2][:, c, 0].sum().real
    info = m.set_body_thickness()[0]
    F = m._solve(0.0, sym != "antisymmetric" and c == 2)[2][:, c, :].real.sum(0) / AREA
    slope, _ = ShockExpansionBody(*_cone(fn, fa), M).lift_slope()
    assert abs(F[0]) == pytest.approx(fac * slope, rel=2e-3)
    assert abs(before) / AREA == pytest.approx(fac * info["linear"], rel=1e-6)
    assert np.sign(F[0]) == np.sign(before)
    if F.size > 1:                                                   # a steady gust of unit angle is an incidence
        assert F[1] == pytest.approx(F[0], rel=1e-9)


def test_very_slender_body_keeps_the_linear_lift():
    """Slender-body limit: dCN/dalpha = 2 with and without the thickness."""
    m = _alone(40, 0, 1.5, n=80)
    d = m.set_body_thickness()[0]
    assert d["linear"] == pytest.approx(2.0, abs=0.03) and d["thick"] == pytest.approx(2.0, abs=0.03)


def test_section_that_is_not_round_stays_linear():
    m = _alone(5, 5, 3.0, kind="ellipse")
    a = m._solve(0.1, True)[2]
    info = m.set_body_thickness()
    assert "not round" in info[0]["left"] and not m.body_thickness
    assert np.array_equal(a, m._solve(0.1, True)[2])


def _wing_body_fin(M, sym, kinds, wing, thick):
    r, half = 0.3, sym != "none"
    s = [Surface("r", (3, r, 0), 1, (3.3, 1.2, 0), 0.8, nchord=3, nspan=3)] if wing else []
    if wing and not half:
        s.append(Surface("l", (3.3, -1.2, 0), 0.8, (3, -r, 0), 1, nchord=3, nspan=3))
    s.append(Surface("fin", (4.2, 0, r), 1.0, (4.6, 0, r + 1), 0.7, nchord=3, nspan=3))
    m = build_mesh(s, sym)
    m = sonic_mesh(m) if M == 1 else panel_mesh(m, "auto", mach=M)
    x = np.linspace(0, 6.0, 25)
    x = np.unique(np.r_[x, 2.0])
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.c_[x, np.interp(x, [0, 2, 6], [0, r, r])], 6.0, 0,
                            6 if half else 12, half)
    bp.symmetry = sym
    zm = SupersonicBodyModel(m, rigid_aero_modes(m, 0.0, kinds), bp, z6.rigid_body_modes(bp, 0.0, kinds), M, 1.0, n_circ=12)
    if thick:
        zm.set_body_thickness()
    return zm


@pytest.mark.parametrize("M, thick", [(1.0, False), (1.4, False), (2.0, True)])
@pytest.mark.parametrize("wing", [True, False])
@pytest.mark.parametrize("sym, kinds", [("symmetric", ("plunge", "pitch")), ("antisymmetric", ("sway", "roll", "yaw"))])
def test_fin_in_the_plane_of_a_half_model(M, thick, wing, sym, kinds):
    """Half model with a centreline fin on the body against the full model (the matrix was singular before)."""
    for k in (0.0, 0.3):
        h = np.asarray(_wing_body_fin(M, sym, kinds, wing, thick).solve(k)[0])
        f = np.asarray(_wing_body_fin(M, "none", kinds, wing, thick).solve(k)[0])
        assert np.abs(2 * h - f).max() < 1e-6 * np.abs(f).max()


def test_setting_that_is_not_read_is_reported():
    from flaap.launcher.parser import parse_text
    from flaap.launcher.specs import resolve
    base = ("model flutter\nstructure goland\naero_method {m}\nmach {M}\nbody_thickness shock_expansion\n{b}")
    body = "body1 tank, 0, 0, -1, 3, 0.1\n"

    def codes(m, M, b):
        r = resolve(parse_text(base.format(m=m, M=M, b=b)))
        rep = r[1] if isinstance(r, tuple) else r.report
        return [d.code for d in rep.diagnostics]
    assert "CFG-BODY-015" in codes("zona7", 2.0, "")
    assert "CFG-BODY-015" not in codes("zona7", 2.0, body)
    assert "CFG-BODY-016" in codes("zona7", 2.0, body)
    assert "CFG-BODY-016" not in codes("zona7", 3.0, body) and "CFG-BODY-016" not in codes("zona7", 2.0, "")
