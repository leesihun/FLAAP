"""model modal, mode static: the static solution of a Nastran deck's own loads with element stresses
(flaap/launcher/static_routes.py)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.nastran_fe import build_nastran_fe, read_fe_deck
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.stress import recover

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "configs" / "modal" / "ex18" / "config_static_stress_spar.txt"

# CoFE system-verification model 003_svanberg_bar (github.com/vtpasquale/NASTRAN_CoFE, MIT, commit be24b924,
# testing/system_verification/003_svanberg_bar/nastran_runs/svanberg.bdf + static.dat)
SVANBERG = """SOL 101
CEND
DISPLACEMENT = ALL
STRESS = ALL
SUBCASE 1
   SPC = 1
   LOAD = 1
BEGIN BULK
MAT1,501,1440.E6,,.33,5.37078819
SPC1,1,123456,1
""" + "".join(f"CBAR,{i},{100 + i},{i},{i + 1},0.,1.,0.\n" for i in range(1, 6)) + \
    "".join(f"GRID,{i},0,{i - 1:.1f},0.0,0.0,0\n" for i in range(1, 7)) + \
    "FORCE,1,6,,1.0E8,0.25,0.5,-1.0\n" + \
    "".join(f"PBAR,{100 + i},501,15000.,2500.,250.,25000.,0.0\n,.1,.1,-0.1,.1,-0.1,-0.1,.1,-0.1\n,0.0,0.0\n"
            for i in range(1, 6)) + "ENDDATA\n"


def _run(tmp_path, **over):
    lines = [ln for ln in EX.read_text().splitlines() if not ln.startswith(("output_dir", "subcase"))]
    lines += [f"{k} {v}" for k, v in over.items()] + ["plots false"]
    cfg = EX.parent / f"_test_static_{tmp_path.name}.txt"
    cfg.write_text("\n".join(lines) + "\n")
    try:
        run_config(str(cfg), output_dir=str(tmp_path), verbose=False)
    finally:
        cfg.unlink()
    return read_result(tmp_path / "static.txt"), read_result(tmp_path / "element_stress.txt"), \
        read_result(tmp_path / "results.txt")


def test_subcases_inherit_the_case_control_above_them(tmp_path):
    p = tmp_path / "d.dat"
    p.write_text("SOL 101\nCEND\nSPC = 7\nSUBCASE 1\n  LOAD = 1\nSUBCASE 20\n  LOAD = 2\n  SPC = 8\nBEGIN BULK\n"
                 "GRID,1,,0.,0.,0.\nENDDATA\n")
    assert read_fe_deck(str(p)).subcases == [{"id": 1, "spc": 7, "load": 1}, {"id": 20, "spc": 8, "load": 2}]


def test_cofe_svanberg_bar_matches_msc_sol101(tmp_path):
    """MSC Nastran 2019 static.f06 of the CoFE case (validation/research/benchmark_search_2026-12-22/
    7_static_stress/003_svanberg_bar/static.f06): grid 6 line 434, bar 1 stresses line 479, external work line 388."""
    p = tmp_path / "svanberg.dat"
    p.write_text(SVANBERG)
    deck = read_fe_deck(str(p))
    fe = build_nastran_fe(deck, stress=True)
    F = fe.load_vector()
    u = fe.static(F)
    tip = u[list(fe.node_ids).index(6)]
    ref = np.array([5.787037E-06, 5.787037E-04, -1.157407E-02, 0.0, 3.472222E-03, 1.736111E-04])
    np.testing.assert_allclose(tip, ref, rtol=1e-6, atol=1e-12)
    assert 0.5 * F @ u.reshape(-1) == pytest.approx(5.9324363E+05, rel=1e-7)
    bar1 = recover(fe.stress_data, fe.info["sections"], fe.nodes, u)["bars"][0]
    assert bar1["axial_stress"] == pytest.approx(1.666667E+03, rel=1e-6)
    assert bar1["stress_max"] == pytest.approx(2.116667E+05, rel=1e-6)          # SA-MAX (end A governs)
    assert bar1["stress_min"] == pytest.approx(-2.083333E+05, rel=1e-6)


def test_cofe_bar_end_moments_and_recovery_point_stresses_follow_nastran_f06(tmp_path):
    """FORCES IN BAR ELEMENTS (plane 1 / 2 moments, same sign as Nastran) and STRESSES IN BAR ELEMENTS (SA1-SA4 at the
    recovery points C-F plus the axial stress, SA-MAX / SA-MIN, SB-MAX / SB-MIN) of the CoFE 003 f06 (static.f06
    lines 450-454 and 479-488 of validation/research/benchmark_search_2026-12-22/7_static_stress/003_svanberg_bar)."""
    p = tmp_path / "svanberg.dat"
    p.write_text(SVANBERG)
    fe = build_nastran_fe(read_fe_deck(str(p)), stress=True)
    bars = recover(fe.stress_data, fe.info["sections"], fe.nodes, fe.static(fe.load_vector()))["bars"]
    b1, b5 = bars[0], bars[4]
    assert [b1[k] for k in ("moment_1a", "moment_2a", "moment_1b", "moment_2b")] == pytest.approx(
        [2.5e8, -5.0e8, 2.0e8, -4.0e8], rel=1e-6)
    assert [b1[k] for k in ("shear_1", "shear_2", "axial_force")] == pytest.approx([5e7, -1e8, 2.5e7], rel=1e-6)
    assert b5["moment_1a"] == pytest.approx(5e7, rel=1e-6) and abs(b5["moment_1b"]) < 1e-3 * 5e7
    ax = 1.666667e3                                          # f06 AXIAL STRESS; SA1 ... are its bending part only
    assert [b1[f"sa{i}"] - ax for i in (1, 2, 3, 4)] == pytest.approx([1.9e5, 2.1e5, -1.9e5, -2.1e5], rel=1e-6)
    assert [b1[f"sb{i}"] - ax for i in (1, 2, 3, 4)] == pytest.approx([1.52e5, 1.68e5, -1.52e5, -1.68e5], rel=1e-6)
    assert [b1[k] for k in ("sa_max", "sa_min", "sb_max", "sb_min")] == pytest.approx(
        [2.116667e5, -2.083333e5, 1.696667e5, -1.663333e5], rel=1e-6)
    assert b1["stress_max"] == pytest.approx(b1["sa_max"]) and b1["stress_min"] == pytest.approx(b1["sa_min"])
    assert b5["sb_max"] == pytest.approx(ax, rel=1e-5) and b5["sb_min"] == pytest.approx(ax, rel=1e-5)


def test_cqud4_mass_follows_the_corner_thicknesses_for_every_stiffness_option(tmp_path):
    """Bevelled CQUAD4 (T1 = T2 = 0, T3 = T4 = T): the lumped GRAV load is 1/3 : 2/3 at the thin : thick side (MSC
    HA144C SUBCASE 2, Listing 7-13 set 1) whether the stiffness uses the mean thickness or the interpolated one."""
    p = tmp_path / "q.bdf"
    p.write_text("SOL 101\nCEND\nSUBCASE 1\n SPC = 1\n LOAD = 2\nBEGIN BULK\nGRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\n"
                 "GRID,3,,1.,1.,0.\nGRID,4,,0.,1.,0.\nCQUAD4,1,1,1,2,3,4,,\n,,0,0.0,0.0,0.02,0.02\n"
                 "PSHELL,1,1,0.02,1,,1\nMAT1,1,7.+10,,0.3,2700.\nGRAV,1,,9.81,0.,0.,-1.\nLOAD,2,1.,1.,1\n"
                 "SPC1,1,123456,1\nENDDATA\n")
    for ct in ("mean", "interp"):
        Fz = build_nastran_fe(read_fe_deck(str(p)), corner_thickness=ct).load_vector(2).reshape(-1, 6)[:, 2]
        assert Fz.sum() == pytest.approx(-2700 * 0.01 * 9.81, rel=1e-9)
        assert Fz / Fz.sum() == pytest.approx([1 / 6, 1 / 6, 1 / 3, 1 / 3], rel=1e-9)


def test_spar_example_against_beam_theory(tmp_path):
    """configs/modal/ex18: SUBCASE 2 (500 N at the tip) against Euler-Bernoulli; SUBCASE 1 adds 1 g by GRAV through
    LOAD 10 (consistent mass, PARAM COUPMASS 1: nodally exact for a uniform load)."""
    E, I2, L, P, c, A, rho, g = 70e9, 1.125e-7, 2.0, 500.0, 0.015, 1.5e-3, 2700.0, 9.81
    st, es, rs = _run(tmp_path / "sc2", subcase=2)
    assert st["load_set"] == 1 and st["subcase"] == 2
    tip = [r for r in st["displacements"] if r["grid"] == 11][0]
    assert tip["t3"] == pytest.approx(-P * L ** 3 / (3 * E * I2), rel=1e-6)
    assert es["critical"][0]["stress"] == pytest.approx(P * L * c / I2, rel=1e-6)
    assert st["external_work"] == pytest.approx(0.5 * P * P * L ** 3 / (3 * E * I2), rel=1e-6)
    st, es, rs = _run(tmp_path / "sc1")
    q = rho * A * g
    tip = [r for r in st["displacements"] if r["grid"] == 11][0]
    assert tip["t3"] == pytest.approx(-P * L ** 3 / (3 * E * I2) - q * L ** 4 / (8 * E * I2), rel=1e-6)
    assert st["load_resultant"][2] == pytest.approx(-(P + q * L), rel=1e-6)
    # end moment of K u: the fixed-end moment q Le^2 / 12 of the consistent GRAV load stays in it (Le = 0.2 m)
    assert es["critical"][0]["stress"] == pytest.approx((P * L + q * L * L / 2 - q * 0.2 ** 2 / 12) * c / I2, rel=1e-6)
    assert rs["status"] == "ok"


def test_static_needs_a_deck_and_an_existing_subcase(tmp_path):
    from flaap.launcher.main import preflight
    p = tmp_path / "config_x.txt"
    p.write_text("model modal\nmode static\nstructure goland\nload_set 0\n")
    codes = {(d.code, d.field) for d in preflight(p)[-1].diagnostics}
    assert ("CFG-ROUTE-003", "structure") in codes and ("CFG-RANGE-012", "load_set") in codes
    with pytest.raises(FileNotFoundError):                      # the run stops: results.txt has the error
        _run(tmp_path / "bad", subcase=9)
    rs = read_result(tmp_path / "bad" / "results.txt")
    assert rs["status"] == "error" and "no SUBCASE 9" in rs["error"]
