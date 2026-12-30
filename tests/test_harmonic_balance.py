"""Harmonic balance of the freeplay route: against time marching, against the describing function, route files, rules."""
from pathlib import Path

import numpy as np
import pytest

from flaap.harmonic_balance import as_multi, harmonic_balance_lco
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.diagnostics import Severity
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from flaap.nonlinear import NonlinearAeroelastic, describing_function_lco, lco_from_history

ROOT = Path(__file__).resolve().parents[1]
SECTION = """model freeplay
mode describing_function
structure section
nonlinearity freeplay
freeplay_deg 1.0
velocities 3.5, 8.5, 6
t_end 40
dt 0.005
plots false
"""
D0 = np.radians(1.0)


@pytest.fixture(scope="module")
def section():
    from flaap.launcher.ext_routes import _nonlinearity, _plant
    from flaap.launcher.specs import resolve as res
    v, _ = res(parse_text(SECTION, ROOT / "x.txt"))
    sysm, rho, info = _plant(v, "structural")
    nl, _ = _nonlinearity(v, info["K_h"])
    return NonlinearAeroelastic(sysm, info["hinge"], nl), rho


def _check(text):
    return resolve(parse_text(text, ROOT / "x.txt"))[1]


def _codes(rep):
    return {d.code for d in rep.diagnostics if d.severity is Severity.ERROR}


def test_one_harmonic_is_the_describing_function(section):
    m, rho = section
    V = np.array([4.0, 6.0, 8.0])
    hb, df = harmonic_balance_lco(m, rho, V, 1), describing_function_lco(m, rho, V)
    for Vi in V:
        assert hb.at(Vi)[-1]["amplitude"][0] == pytest.approx(df.amplitude(Vi).max(), rel=1e-3)
        assert df.stable[np.isclose(df.V, Vi)].any()
        assert hb.kind[hb.at(Vi)[-1]["nearest"]] == "stable"
        assert hb.at(Vi)[-1]["omega"] == pytest.approx(df.frequency(Vi).max(), rel=1e-3)


def test_harmonics_approach_time_marching(section):
    m, rho = section
    r = m.simulate(6.0, rho, 60.0, x0={"delta": 3 * D0}, dt=0.005)
    li = r.lco()
    err = []
    for n in (1, 7, 15):
        c = harmonic_balance_lco(m, rho, np.array([5.0, 6.0, 7.0]), n).at(6.0)[-1]
        err.append(abs(c["amplitude"][0] / li.amplitude - 1))
    assert err[1] < 5e-3 and err[2] < 1e-3 and err[2] < err[1] < err[0]


def test_start_state_lies_on_the_cycle(section):
    m, rho = section
    mm = as_multi(m)
    hb = harmonic_balance_lco(m, rho, np.array([5.0, 6.0, 7.0]), 9)
    c = hb.at(6.0)[-1]
    r = mm.simulate(6.0, rho, 3.0, x0=hb.start[c["nearest"]], dt=0.002)
    li = lco_from_history(r.t, r.deltas[:, 0])
    assert li.amplitude == pytest.approx(c["amplitude"][0], rel=0.01)
    assert li.frequency == pytest.approx(c["omega"] / 2 / np.pi, rel=0.01)


def test_route_section(tmp_path):
    cfg = tmp_path / "c.txt"
    cfg.write_text(SECTION + "lco_harmonics 7\ntm_velocities 6.0\n", encoding="utf-8")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert s["lco_method"] == "harmonic balance" and s["lco_harmonics"] == 7
    row = s["time_marching"][0]
    assert row["kind"] == "lco" and row["A_hb_deg"] == pytest.approx(row["A_tm_deg"], rel=0.01)
    assert row["mean_hb_deg"] == 0
    c = read_result(tmp_path / "out" / "curves_lco_df.txt")
    assert c["meta"]["method"] == "harmonic balance" and "A [deg]:stable 1" in c["curves"]


def test_route_preloaded_section(tmp_path):
    cfg = tmp_path / "c.txt"
    cfg.write_text(SECTION.replace("nonlinearity freeplay", "nonlinearity preloaded\npreload_deg 0.3")
                   + "tm_velocities 8.0\n", encoding="utf-8")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    row = s["time_marching"][0]
    assert s["lco_harmonics"] == 7
    assert row["A_hb_deg"] == pytest.approx(row["A_tm_deg"], rel=0.01)
    assert row["mean_hb_deg"] == pytest.approx(row["mean_tm_deg"], rel=0.03) and row["mean_tm_deg"] > 0.1


def test_classical_describing_function_stays_the_default(tmp_path):
    cfg = tmp_path / "c.txt"
    cfg.write_text(SECTION + "tm_velocities 6.0\n", encoding="utf-8")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert "lco_method" not in s and "A_df_deg" in s["time_marching"][0]


def _example(tmp_path, **kw):
    src = ROOT / "configs" / "freeplay" / "ex10"
    keep = [ln for ln in next(src.glob("config_*.txt")).read_text(encoding="utf-8").splitlines()
            if ln.split()[:1] and ln.split()[0] not in (*kw, "structure_file", "output_dir")]
    cfg = tmp_path / "c.txt"
    cfg.write_text("\n".join(keep + [f"structure_file {(src / 'wing_flap_hinge.bdf').as_posix()}"]
                             + [f"{k} {v}" for k, v in kw.items()]) + "\n", encoding="utf-8")
    return cfg


def test_two_elements_with_a_steady_load(tmp_path):
    cfg = _example(tmp_path, velocities="60, 68, 3", tm_velocities="64", nmodes="5", plots="false")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    rows = s["time_marching"]
    assert [r["element"] for r in rows] == ["inboard_hinge", "outboard_hinge"]
    for r in rows:
        assert r["kind"] == "lco"
        assert r["A_hb_deg"] == pytest.approx(r["A_tm_deg"], rel=0.02)
        assert r["f_hb_hz"] == pytest.approx(r["f_tm_hz"], rel=2e-3)
        assert r["mean_hb_deg"] > 0.01
    c = read_result(tmp_path / "out" / "curves_lco_df.txt")["curves"]
    assert {"A inboard_hinge [deg]:stable 1", "A outboard_hinge [deg]:stable 1", "f [Hz]:stable 1"} <= set(c)


@pytest.mark.parametrize("n, bad", [("1", False), ("25", False), ("0", True), ("26", True), ("2.5", True)])
def test_rule_number_of_harmonics(n, bad):
    assert (_codes(_check(SECTION + f"lco_harmonics {n}\n")) != set()) is bad


def test_rule_mode():
    rep = _check(SECTION.replace("mode describing_function", "mode time") + "velocity 6\nlco_harmonics 7\n")
    assert any(d.code == "CFG-KEY-003" and "lco_harmonics" in f"{d.field} {d.message}" for d in rep.diagnostics)


def test_rule_cubic_with_angle_of_attack(tmp_path):
    from flaap.launcher.parser import parse_config
    cfg = _example(tmp_path, nonlinear2="cubic celas=9002 k3=1.0e6 scale=1.0 name=outboard_hinge")
    assert "CFG-NL-019" in _codes(resolve(parse_config(cfg))[1])
    cfg = _example(tmp_path, nonlinear2="cubic celas=9002 k3=1.0e6 scale=1.0 name=outboard_hinge", alpha0="0")
    assert not _codes(resolve(parse_config(cfg))[1])


def test_exact_marching_returns_to_a_corner_within_one_step(tmp_path):
    """A path that crosses a corner of the spring and comes back to it inside one output step stopped the exact march
    ("stalled ... corner switches")."""
    src = ROOT / "configs" / "freeplay" / "ex7"
    drop = ("structure_file", "output_dir", "nonlinear1", "velocity", "t_end", "dt", "nonlinear_scan", "alpha0")
    keep = [ln for ln in next(src.glob("config_*.txt")).read_text(encoding="utf-8").splitlines()
            if ln.split()[:1] and ln.split()[0] not in drop]
    cfg = tmp_path / "c.txt"
    cfg.write_text("\n".join(keep + [
        f"structure_file {(src / 'wing_flap_hinge.bdf').as_posix()}", "nonlinear_scan none", "velocity 70", "alpha0 3.0",
        "nonlinear1 freeplay celas=9001 gap=0.5 initial=2.5 name=hinge", "t_end 1.0", "dt 0.001", "plots false"]) + "\n",
        encoding="utf-8")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert s["lco"]["V"] == 70 and s["lco"]["switches"] > 0


def test_several_elements_stop_when_the_motion_grows_without_limit(section):
    m, rho = section
    mm = as_multi(m)
    a = m.simulate(6.0, rho, 5.0, x0={"delta": 3 * D0}, dt=0.005)
    b = mm.simulate(6.0, rho, 5.0, x0=mm.initial_amplitudes(6.0, rho, [3 * D0]), dt=0.005)
    assert b.status == "ok" and np.allclose(b.deltas[:, 0], a.delta, atol=1e-6 * D0)
    r = mm.simulate(30.0, rho, 60.0, x0=mm.initial_amplitudes(30.0, rho, [3 * D0]), dt=0.005)     # far above V_f
    assert r.diverged and r.t_stop < 60.0 and r.t[-1] == pytest.approx(r.t_stop, abs=0.0051)
    li = r.element_lco(0)
    assert li.kind == "growing" and np.isnan(li.amplitude)
