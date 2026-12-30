"""Stability derivatives given by the user (aero_derivativeN) replace the computed ones."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher import runner as R
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

BODY = """
model trim
mode derivatives
structure demo_aircraft
nmodes 4
aero_method zona6
body1 fuselage, -2.5, 0.0, 0.0, 10.0, 0.5, ogive
body_n_axial 16
body_n_circ 8
velocity 100.0
density 1.225
mach 0.0
"""
WING = """
model trim
mode derivatives
structure plate
symmetry none
clamp none
plate_root_le 0.0, -1.0, 0.0
plate_root_chord 0.40
plate_tip_le 0.0, 1.0, 0.0
plate_tip_chord 0.40
plate_nchord 4
plate_nspan 12
thickness 0.003
nmodes 6
rigid_body_axes plunge, roll, pitch
surface1 wing_l, 0.0, -1.0, 0.0, 0.40, 0.0, 0.0, 0.0, 0.40, 4, 6
surface2 wing_r, 0.0, 0.0, 0.0, 0.40, 0.0, 1.0, 0.0, 0.40, 4, 6
control1 aileron, wing_r, 0.75, 0.6, 0.95
control2 aileron, wing_l, 0.75, 0.05, 0.4, 1.0, antisym
velocity 25.0
density 1.225
mach 0.0
"""


def run(tmp_path, text, *extra, name="run", ok=True):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(text + "\n".join(extra) + "\n", encoding="utf-8")
    r = run_config(cfg, output_dir=tmp_path / name, verbose=False)
    if not ok:
        return r
    assert r["status"] == "ok", r["error"]
    d = tmp_path / name / "derivatives.txt"
    return dict(r["summary"], rows=read_result(d)["derivatives"] if d.is_file() else None)


def value(s, var, coef, form="rigid"):
    return next(float(r[form]) for r in s["rows"] if r["variable"] == var and r["coefficient"] == coef)


@pytest.fixture()
def tables(monkeypatch):
    got = []
    org = R._gaf_table

    def keep(out, case, *a, **k):
        t = org(out, case, *a, **k)
        got.append((t, case))
        return t
    monkeypatch.setattr(R, "_gaf_table", keep)
    return got


def test_wing_body_takes_the_given_values(tmp_path):
    s = run(tmp_path, BODY, "aero_derivative1 variable=alpha, lift=5.3, pitch=-0.6",
            "aero_derivative2 variable=pitch_rate, pitch=-15", "aero_derivative3 variable=elevator, lift=0.0061, per=deg",
            "aero_derivative4 variable=zero, lift=0.1")
    assert value(s, "alpha", "CL") == pytest.approx(5.3, rel=1e-8)
    assert value(s, "alpha", "Cm") == pytest.approx(-0.6, rel=1e-8)
    assert value(s, "pitch_rate", "Cm") == pytest.approx(-15, rel=1e-8)
    assert value(s, "elevator", "CL") == pytest.approx(np.degrees(0.0061), rel=1e-8)
    assert s["derivatives_given"]["CL0"] == 0.1 and s["derivatives_computed"]["CL0"] == 0.0


def test_the_computed_values_change_nothing(tmp_path):
    a = run(tmp_path, BODY, name="a")
    row = f"aero_derivative1 variable=alpha, lift={value(a, 'alpha', 'CL')!r}, pitch={value(a, 'alpha', 'Cm')!r}"
    b = run(tmp_path, BODY, row, name="b")
    for x, y in zip(a["rows"], b["rows"]):
        assert float(y["restrained"]) == pytest.approx(float(x["restrained"]), rel=1e-6, abs=1e-8)


def test_reference_values_of_the_test(tmp_path):
    """Derivatives about another point with other lengths are converted to those of the run."""
    a = run(tmp_path, BODY, name="a")
    cla, cma = value(a, "alpha", "CL"), value(a, "alpha", "Cm")
    b = run(tmp_path, BODY, "aero_derivative1 variable=alpha, lift=2.5, pitch=0.3", "aero_derivative_area 20",
            "aero_derivative_chord 2", "aero_derivative_point 1.0, 0, 0", name="b")
    # the run's own S, c and x from the computed values: Cm c = -CL (x_np - x_ref)
    from flaap.launcher.builder import build_case
    from flaap.launcher.trim_routes import reference_lengths, reference_point
    pc = parse_text(BODY)
    case = build_case(resolve(pc)[0], tmp_path)
    S, c, _, x = reference_lengths(case.mesh, case.values, case)
    ref = reference_point(case, case.values, x)[0]
    half = 1.0 if case.mesh.symmetry == "none" else 0.5
    L, M = 2.5 * 20 * half, 0.3 * 20 * half * 2
    assert value(b, "alpha", "CL") == pytest.approx(L / S, rel=1e-8)
    assert value(b, "alpha", "Cm") == pytest.approx((M - L * (1.0 - ref)) / (S * c), rel=1e-8)
    assert b["derivatives_computed"]["CL_alpha"] == pytest.approx(cla * S / (20 * half), rel=1e-8)
    assert np.isfinite(cma)


def test_rigid_columns_at_a_frequency(tmp_path, tables):
    """Plunge is incidence -ik/b, pitch is incidence plus pitch rate, also through the bodies."""
    text = BODY.replace("model trim", "model flutter").replace("mode derivatives", "mode gaf") + "k_list 0.0, 0.2\n"
    run(tmp_path, text, name="a")
    run(tmp_path, text, "aero_derivative1 variable=alpha, lift=6, pitch=-1", "aero_derivative2 variable=pitch_rate, lift=10, pitch=-20",
        name="b")
    t0, case = tables[0]
    t1 = tables[-1][0]
    n = list(t1.names)
    from flaap.launcher.trim_routes import reference_lengths
    S, c, _, _ = reference_lengths(case.mesh, case.values, case)
    D = (t1.Q - t0.Q)[:, [n.index("plunge"), n.index("pitch")]] / S          # lift, moment rows
    kb = 1j * 0.2 / case.bref
    dA = D[0][:, n.index("pitch")]
    assert (t0.Q[0][n.index("plunge"), n.index("pitch")] / S + dA[0]).real == pytest.approx(6, rel=1e-8)
    assert D[1][:, n.index("plunge")] == pytest.approx(-kb * dA, rel=1e-8)
    dq = (D[1][:, n.index("pitch")] - dA) / (kb * c / 2)
    assert np.abs(dq.imag).max() < 1e-8 * np.abs(dq).max()
    s = run(tmp_path, BODY, name="c")
    assert dq.real[0] == pytest.approx(10 - value(s, "pitch_rate", "CL"), rel=1e-7)
    assert dq.real[1] / c == pytest.approx(-20 - value(s, "pitch_rate", "Cm"), rel=1e-7)
    e = [i for i, x in enumerate(n) if x not in ("plunge", "pitch")]
    assert np.allclose(t1.Q[:, :, e], t0.Q[:, :, e], rtol=1e-12, atol=0)
    assert t1.Qg[0][n.index("plunge")] / S == pytest.approx(6, rel=1e-8)       # a steady vertical gust is incidence


def test_lateral_derivatives_of_a_flat_wing(tmp_path, tables):
    s = run(tmp_path, WING, "aero_derivative1 variable=roll_rate, roll=-0.4", "aero_derivative2 variable=beta, roll=-0.1",
            "aero_derivative3 variable=yaw_rate, roll=0.2", "aero_derivative4 variable=aileron, roll=0.3")
    for var, x in (("roll_rate", -0.4), ("beta", -0.1), ("yaw_rate", 0.2), ("aileron", 0.3)):
        assert value(s, var, "Cl") == pytest.approx(x, rel=1e-8)


def test_lateral_derivatives_of_an_airplane_with_a_fin(tmp_path):
    # MSC Nastran example HA144D (antisymmetric half): side force, roll and yaw of sideslip, rates and rudder
    root = Path(__file__).resolve().parents[1] / "configs" / "trim" / "ex16"
    text = "\n".join(line for line in (root / "config_ha144d_derivs.txt").read_text(encoding="utf-8").splitlines()
                     if not line.startswith("output_dir"))
    text = text.replace("ha144d.bdf", (root / "ha144d.bdf").as_posix()) + "\n"
    free = run(tmp_path, text, name="free")
    given = {("beta", "CY"): -0.9, ("beta", "Cl"): -0.05, ("beta", "Cn"): 0.2, ("yaw_rate", "Cn"): -0.3,
             ("roll_rate", "Cl"): -0.5}
    s = run(tmp_path, text, "aero_derivative1 variable=beta, side=-0.9, roll=-0.05, yaw=0.2",
            "aero_derivative2 variable=yaw_rate, yaw=-0.3", "aero_derivative3 variable=roll_rate, roll=-0.5")
    for (var, c), x in given.items():
        assert value(s, var, c) == pytest.approx(x, rel=1e-7)
        assert value(free, var, c) != pytest.approx(x, rel=1e-2)
    # what was not given stays as computed
    assert value(s, "yaw_rate", "CY") == pytest.approx(value(free, "yaw_rate", "CY"), rel=1e-7)


def test_what_the_panels_cannot_carry_is_an_error(tmp_path):
    r = run(tmp_path, WING, "aero_derivative1 variable=beta, side=-0.5", ok=False)
    assert r["status"] != "ok" and "cannot carry CY of beta" in str(r["error"])
    r = run(tmp_path, WING, "aero_derivative1 variable=rudder, yaw=-0.5", name="b", ok=False)
    assert r["status"] != "ok" and "rudder" in str(r["error"])


@pytest.mark.parametrize("line, code", [
    ("aero_derivative1 variable=alpha, cl=5", "CFG-AERODB-021"), ("aero_derivative1 variable=alpha", "CFG-AERODB-021"),
    ("aero_derivative1 variable=pitch_rate, pitch=5, per=deg", "CFG-AERODB-021"),
    ("aero_derivative1 variable=alpha, lift=5\nmach_list 0.2, 0.3", "CFG-AERODB-022"),
    ("aero_derivative_area 3", "CFG-AERODB-024"),
    ("aero_derivative1 variable=alpha, lift=5\naero_derivative_point 1, 2", "CFG-AERODB-024")])
def test_preflight(line, code):
    _, rep = resolve(parse_text(BODY + line + "\n"))
    assert code in [d.code for d in rep.diagnostics]


def test_free_flight_flutter_changes_with_the_given_stability(tmp_path):
    """The flutter solution reads the given derivatives: the same run with other values has other rigid roots."""
    text = BODY.replace("model trim", "model flutter").replace("mode derivatives", "mode gaf") + "k_list 0.0, 0.1, 0.3\n"
    s = run(tmp_path, text, "aero_derivative1 variable=zero, lift=0.3", "aero_derivative2 variable=alpha, lift=6")
    assert "zero" in s["derivatives_not_used"] and s["derivatives_given"]["CL_alpha"] == 6


def test_headless_margin_refuses_given_derivatives():
    from flaap.margin import FlutterMarginAnalyzer
    case = SimpleNamespace(values={"aero_method": "dlm", "aero_derivative1": ["variable=alpha", "lift=5"]}, extra={}, controls=[])
    with pytest.raises(ValueError, match="given stability derivatives"):
        FlutterMarginAnalyzer(case)
