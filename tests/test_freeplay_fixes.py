"""Regression tests of the freeplay time marching (flaap.nonlinear, flaap.nonlinear_fe) and of the section plant of the
freeplay route (pitch freeplay, flap rms).

Plant: Wang, Wu & Yang (2021) plunge-pitch section with pitch freeplay (Table A1, per unit span; the inputs of
validation/research/run_2026-12-14/fix_freeplay/configs/config_wang_time.txt).  Reference numbers are FLAAP's own
(exact vs event marching, single vs multi-element marcher) plus the 2-D LCO found in run_2026-12-14/freeplay_cause
(20 m/s, alpha0 = delta: half peak-to-peak / delta = 0.325, 4.25 Hz; linear flutter 26.17 m/s)."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from flaap.models.typical_section import TypicalSection, theodorsen_rfa
from flaap.nonlinear import Freeplay, NonlinearAeroelastic, lco_from_history
from flaap.nonlinear_fe import Element, MultiNonlinearAeroelastic, make_law
from flaap.timedomain import AeroelasticSystem

RHO = 1.225
D = np.radians(0.05)                       # half gap
_B, _A, _L = 0.100, -0.250, 0.400
_M, _S, _IA, _KH, _KA, _CH, _CA = 2.900, -0.029, 0.024, 2372.0, 35.50, 3.32, 0.04
KA = _KA / _L

WANG_CFG = """model freeplay
structure section
section_flap false
freeplay_dof alpha
nonlinearity freeplay
freeplay_deg 0.05
density 1.225
section_b 0.1
section_a -0.25
section_mass 7.25
section_total_mass 7.25
section_span 1
section_x_alpha 0.1
section_r_alpha2 0.8275862069
section_f_h 4.551750777
section_f_alpha 6.121088904
section_zeta 0.02001482267, 0.0216675695
initial_deflection_deg 0.05
t_end 20.0
dt 0.002
plots false
animation false
"""


def _system():
    dummy = TypicalSection(b=_B, a=_A, c=0.5, m_W=1, m_T=1, x_alpha=0, x_beta=0, r_alpha2=1, r_beta2=1,
                           omega_h=1, omega_alpha=1, omega_beta=1)
    r3 = theodorsen_rfa(dummy, gust=False)
    rfa = replace(r3, A=r3.A[:, :2, :2].copy(), names=["h", "alpha"])
    return AeroelasticSystem(np.array([[_M, _S], [_S, _IA]]) / _L, np.diag([_KH, _KA]) / _L, rfa,
                             C=np.diag([_CH, _CA]) / _L)


@pytest.fixture(scope="module")
def wang():
    return NonlinearAeroelastic(_system(), "alpha", Freeplay(KA, D))


def _halfpp(r, t0):
    a = r.dof("alpha")[r.t > t0]
    return 0.5 * np.ptp(a) / D


# ---------------------------------------------------------------- A: event before the first output time
def test_events_terminal_event_before_first_output(wang):
    """The corner is crossed inside the first output step: solve_ivp returns sol.t / sol.y as empty lists (this
    raised AttributeError: 'list' object has no attribute 'size')."""
    x0 = {"alpha": 0.99 * D, "etad_alpha": 1.0}
    re_ = wang.simulate(20.0, RHO, 1.0, x0=x0, dt=0.002, method="events")
    rx = wang.simulate(20.0, RHO, 1.0, x0=x0, dt=0.002, method="exact")
    assert re_.nswitch > 0 and re_.status == "ok"
    assert np.max(np.abs(re_.delta - rx.delta)) < 1e-4 * D


# ---------------------------------------------------------------- B: start exactly on the gap edge at rest
def test_corner_start_picks_side_by_acceleration(wang):
    L = wang.linear(20.0, RHO)
    x0 = wang.initial_state(20.0, RHO, alpha=D)
    assert L["cd"] @ x0 == 0.0
    acc = wang._corner_rate(L, x0)
    assert acc > 0                                       # the pitch accelerates out of the gap
    assert wang.nl.segment_of(D, acc) == 2               # upper (stiff) segment, not the gap


@pytest.mark.parametrize("method", ["exact", "events"])
def test_edge_start_marches(wang, method):
    """alpha0 = delta, zero rate: the marchers used to switch forever at t = 0 (time never advanced)."""
    r = wang.simulate(20.0, RHO, 8.0, x0={"alpha": D}, dt=0.002, method=method)
    assert r.status == "ok" and r.t[-1] == pytest.approx(8.0)
    assert np.ptp(r.delta) > 0.1 * D                     # the pitch left the corner
    li = lco_from_history(r.t, r.dof("alpha"), window=3.0)
    assert li.kind == "lco"
    assert _halfpp(r, 5.0) == pytest.approx(0.325, abs=0.005)
    assert li.frequency == pytest.approx(4.25, abs=0.02)


def test_edge_start_exact_equals_events(wang):
    rx = wang.simulate(20.0, RHO, 3.0, x0={"alpha": D}, dt=0.002, method="exact")
    re_ = wang.simulate(20.0, RHO, 3.0, x0={"alpha": D}, dt=0.002, method="events")
    assert rx.nswitch == re_.nswitch
    assert np.max(np.abs(rx.delta - re_.delta)) < 1e-4 * D


def test_edge_start_multi_element_marcher(wang):
    """nonlinear_fe._march_multi_exact (several elements) started on a corner at rest: element 1 = the pitch
    freeplay, element 2 = a linear plunge spring (no corner), so the result must equal the one-element march."""
    sysm = _system()
    e1 = Element("pitch", np.array([0.0, 1.0]), Freeplay(KA, D), K_nom=KA)
    e2 = Element("plunge", np.array([1.0, 0.0]), make_law("freeplay", _KH / _L, gap=0.0), K_nom=_KH / _L, unit="m")
    mm = MultiNonlinearAeroelastic(sysm, [e1, e2])
    x0 = wang.initial_state(20.0, RHO, alpha=D)
    rm = mm.simulate(20.0, RHO, 2.0, x0=x0, dt=0.002, method="exact")
    r1 = wang.simulate(20.0, RHO, 2.0, x0=x0, dt=0.002, method="exact")
    assert np.ptp(rm.deltas[:, 0]) > 0.1 * D             # not stuck on the corner
    assert np.max(np.abs(rm.deltas[:, 0] - r1.delta)) < 1e-6 * D


# ---------------------------------------------------------------- C: divergence guard
@pytest.mark.parametrize("method", ["exact", "events"])
def test_divergence_stops_with_status(wang, method):
    """Above the linear flutter speed (26.17 m/s) the response grows without bound: the march stops at
    1e6 half-gaps and reports 'diverged' instead of running into overflow (or for minutes with RK45)."""
    r = wang.simulate(30.0, RHO, 60.0, x0={"alpha": 5 * D}, dt=0.002, method=method)
    assert r.status == "diverged" and r.diverged
    assert 1.0 < r.t_stop < 60.0
    assert r.t[-1] <= r.t_stop + 1e-12 and r.t.size == r.x.shape[0]
    assert np.all(np.isfinite(r.x))
    assert np.max(np.abs(r.delta)) > 1e5 * D
    assert r.lco().kind == "growing"


def test_divergence_guard_off(wang):
    r = wang.simulate(30.0, RHO, 2.0, x0={"alpha": 5 * D}, dt=0.002, method="exact", diverge=0)
    assert r.status == "ok" and r.t[-1] == pytest.approx(2.0)


def test_route_reports_divergence(tmp_path):
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    cfg = tmp_path / "config_div.txt"
    cfg.write_text(WANG_CFG.replace("t_end 20.0", "t_end 60.0").replace("initial_deflection_deg 0.05",
                                                                          "initial_deflection_deg 0.25")
                   + "mode time\nvelocity 30.0\n")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]["lco"]
    assert s["status"] == "diverged" and s["kind"] == "growing" and s["t_stop_s"] < 60.0


# ---------------------------------------------------------------- E: pitch freeplay of the section plant
def test_route_pitch_freeplay_wang(tmp_path):
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    cfg = tmp_path / "config_wang.txt"
    cfg.write_text(WANG_CFG + "mode time\nvelocity 20.0\n")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    r = read_result(tmp_path / "out" / "results.txt")
    s = r["summary"]
    assert s["freeplay_dof"] == "alpha"
    assert s["K_h"] == pytest.approx(KA, rel=1e-6)
    assert s["lco"]["kind"] == "lco"
    assert s["lco"]["amplitude_deg"] / 0.05 == pytest.approx(0.325, abs=0.005)
    assert s["lco"]["mean_deg"] / 0.05 == pytest.approx(1.0, abs=0.06)          # 2-D LCO on the gap edge
    assert s["lco"]["freq_hz"] == pytest.approx(4.25, abs=0.02)
    assert "flap_rel_rms_deg" not in s["lco"]                                     # no flap


def test_route_pitch_freeplay_linear_flutter(tmp_path):
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    cfg = tmp_path / "config_wang_df.txt"
    cfg.write_text(WANG_CFG + "mode describing_function\nvelocities 20.0, 30.0, 11\ntm_velocities 20.0\n")
    run_config(cfg, output_dir=tmp_path / "out", verbose=False)
    s = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert s["V_f_linear"] == pytest.approx(26.17, abs=0.02)


def _codes(text):
    from flaap.launcher import parse_text, resolve
    _, rep = resolve(parse_text(text))
    return rep, {d.code for d in rep.diagnostics}


def test_preflight_section_freeplay_keys():
    rep, _ = _codes(WANG_CFG + "mode time\nvelocity 20\n")
    assert not rep.has_errors()
    rep, codes = _codes(WANG_CFG.replace("freeplay_dof alpha", "freeplay_dof beta") + "mode time\nvelocity 20\n")
    assert rep.has_errors() and "CFG-NL-018" in codes           # no flap, but freeplay on the flap hinge
    rep, codes = _codes(WANG_CFG.replace("freeplay_dof alpha", "freeplay_dof h") + "mode time\nvelocity 20\n")
    assert rep.has_errors() and "CFG-NL-018" in codes
    rep, codes = _codes(WANG_CFG.replace("section_flap false\n", "") + "mode time\nvelocity 20\n")
    assert rep.has_errors() and "CFG-SECTION-002" in codes      # 2 damping ratios need section_flap false
    rep, codes = _codes("model freeplay\nstructure goland_flap\nfreeplay_dof alpha\n")
    assert not rep.has_errors() and "CFG-NL-018" in codes       # warning: section only


# ---------------------------------------------------------------- D: flap rms (relative and absolute)
def test_route_flap_rms_section(tmp_path):
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    root = Path(__file__).resolve().parents[1]
    run_config(root / "configs/freeplay/ex2/config_section_time.txt", output_dir=tmp_path / "fp", verbose=False)
    s = read_result(tmp_path / "fp" / "results.txt")["summary"]
    lco = s["lco"]
    assert lco["flap_rel_rms_deg"] > 0 and lco["flap_abs_rms_deg"] > 0
    assert "alpha + beta" in s["flap_rms_note"]
    # a sinusoid of half peak-to-peak A has rms A / sqrt(2); the flap LCO is close to that
    assert lco["flap_rel_rms_deg"] == pytest.approx(lco["amplitude_deg"] / np.sqrt(2), rel=0.3)
