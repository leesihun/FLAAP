"""Strip theory in the response routes: box pressures that carry the section loads, gust response against the DLM."""
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModes
from flaap.aero.rfa import fit_roger
from flaap.aero.strip import mesh_strips, strip_mesh_table
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config

ROOT = Path(__file__).resolve().parents[1]


def _mesh_modes(nchord=5, taper=0.6, flap=None):
    m = build_mesh([Surface("wing", (0, 0, 0), 2.0, (0.4, 6, 0), 2.0 * taper, nchord, 4)], "symmetric")
    xc, xf, y = m.colloc[:, 0], 0.5 * (m.A[:, 0] + m.B[:, 0]), m.colloc[:, 1]
    cols = [(y ** 2, y ** 2, 0 * y), (-(xc - 0.7) * y, -(xf - 0.7) * y, -y)]
    hinge = None
    if flap is not None:
        c = m.corners
        le = 0.5 * (c[:, 0, 0] + c[:, 1, 0])
        hinge = np.where(m.chord_index >= flap, 0.0, np.nan)
        for s in np.unique(m.strip_id):
            r = m.strip_id == s
            hinge[r & np.isfinite(hinge)] = le[r & (m.chord_index == flap)][0]
        on = np.isfinite(hinge)
        cols.append(tuple(np.where(on, a, 0.0) for a in (-(xc - np.nan_to_num(hinge)), -(xf - np.nan_to_num(hinge)), -1.0 + 0 * y)))
    h = [np.array([c[i] for c in cols]).T for i in range(3)]
    return m, AeroModes(h[0], h[2], h[1], [f"m{i}" for i in range(len(cols))]), hinge


@pytest.mark.parametrize("nchord, flap", [(2, None), (5, None), (3, 2), (6, 4), (4, 1)])
def test_box_pressures_carry_the_strip_loads(nchord, flap):
    """Virtual work of the box forces = generalized forces of the strips, for heave, pitch and flap motion, all k."""
    m, md, hinge = _mesh_modes(nchord, flap=flap)
    t = strip_mesh_table(m, md, 0.3, 1.0, [0.0, 0.2, 1.0], strips=mesh_strips(m, md, hinge), pressures=True)
    Q = np.einsum("b,bi,kbj->kij", m.area, md.h_f, t.cp)
    Qg = np.einsum("b,bi,kb->ki", m.area, md.h_f, t.cpg)
    np.testing.assert_allclose(Q, t.Q, rtol=1e-9, atol=1e-9 * np.abs(t.Q).max())
    np.testing.assert_allclose(Qg, t.Qg, rtol=1e-9, atol=1e-9 * np.abs(t.Qg).max())


def test_too_few_boxes_is_refused():
    m, md, hinge = _mesh_modes(1)
    with pytest.raises(ValueError, match="at least 2 boxes"):
        strip_mesh_table(m, md, 0.0, 1.0, [0.1], pressures=True)


def test_an_all_movable_control_is_a_rigid_pitch():
    m, md, hinge = _mesh_modes(4, flap=0)
    a, b = (strip_mesh_table(m, md, 0.3, 1.0, [0.0, 0.2, 1.0], strips=mesh_strips(m, md, h), pressures=True)
            for h in (hinge, None))
    np.testing.assert_allclose(a.Q, b.Q, atol=1e-9 * np.abs(b.Q).max())
    np.testing.assert_allclose(a.cp, b.cp, atol=1e-9 * np.abs(b.cp).max())


@pytest.mark.parametrize("flap", [None, 4])
def test_rational_fit_of_the_section_table(flap, tmp_path):
    """k ln k of Theodorsen's function at k = 0: without the slope condition and with low lag roots the fit is good;
    the mark of the table survives a subset and a stored file."""
    m, md, hinge = _mesh_modes(6, flap=flap)
    t = strip_mesh_table(m, md, 0.0, 1.0, np.r_[0.0, np.geomspace(0.02, 2.0, 16)], strips=mesh_strips(m, md, hinge))
    assert t.sectional and t.subset([0, 1]).sectional and t.motion_only().sectional
    assert fit_roger(t, 4).fit_error < 0.005
    assert fit_roger(replace(t, sectional=False), 4).fit_error > 0.015


GUST = """model gust
mode discrete
structure goland
symmetry {sym}
nmodes 3
mach 0.0
velocity 60
density 1.225
gust_velocity 10
gust_gradients {grad}
nchord 6
nspan 12
plots false
station1 root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0
"""


def _root(tmp_path, meth, **kw):
    c = tmp_path / f"{meth}.txt"
    c.write_text(GUST.format(**kw) + f"aero_method {meth}\n", encoding="utf-8")
    run_config(str(c), output_dir=str(tmp_path / meth), verbose=False)
    return read_result(tmp_path / meth / "results.txt")["summary"]["root_loads"]


def test_slow_gust_gives_the_section_lift_slope(tmp_path):
    """Gradient of 200 m, clamped wing: the root force is close to 2 pi q S w / V."""
    s = _root(tmp_path, "strip", sym="none", grad="200, 200, 1")
    qS = 0.5 * 1.225 * 60.0 ** 2 * 1.8288 * 6.096
    assert abs(s["Fz_max"] / (qS * 10.0 / 60.0) / (2 * np.pi) - 1.0) < 0.05


def test_gust_loads_are_above_the_dlm_ones(tmp_path):
    """Two-dimensional sections carry more lift than the wing of aspect ratio 6.7, by less than (A + 2) / A + margin."""
    p = {meth: _root(tmp_path, meth, sym="symmetric", grad="20, 60, 3") for meth in ("dlm", "strip")}
    for load in ("Fz_max", "Mx_max"):
        assert 1.05 < p["strip"][load] / p["dlm"][load] < 1.6, load


def test_ase_and_its_fit_with_strip_theory(tmp_path):
    run_config(str(ROOT / "configs/ase/ex5/config_goland_general_fs.txt"), output_dir=str(tmp_path), verbose=False,
               overrides={"aero_method": "strip", "plots": False})
    s = read_result(tmp_path / "results.txt")["summary"]
    assert s["rfa_fit_error"] < 0.03


def test_a_built_in_ase_plant_says_that_the_method_is_not_used():
    _, rep = resolve(parse_text("model ase\nmode flutter_suppression\nstructure goland_flap\naero_method strip\n"))
    assert ("CFG-NL-001", "aero_method") in [(d.code, d.field) for d in rep.diagnostics]


def test_preflight_takes_strip_theory_in_the_response_routes():
    for text in ("model gust\nmode discrete\n", "model transient\nmode force\n", "model maneuver\nmode abrupt\n"):
        _, rep = resolve(parse_text(text + "structure goland\naero_method strip\nvelocity 60\n", ROOT / "x.txt"))
        assert "CFG-STRIP-001" not in [d.code for d in rep.diagnostics]


def _flapped(surfaces):
    """Heave, pitch and rotation of the last quarter chord of an unswept wing of chord 2 on any set of surfaces."""
    m = build_mesh(surfaces, "symmetric")
    xc, xf, y = m.colloc[:, 0], 0.5 * (m.A[:, 0] + m.B[:, 0]), m.colloc[:, 1]
    on = xc > 1.5
    cols = [(y, y, 0 * y), (-(xc - 0.7), -(xf - 0.7), -1.0 + 0 * y),
            tuple(np.where(on, a, 0.0) for a in (-(xc - 1.5), -(xf - 1.5), -1.0 + 0 * y))]
    h = [np.array([c[i] for c in cols]).T for i in range(3)]
    return m, AeroModes(h[0], h[2], h[1], ["heave", "pitch", "flap"]), on


def test_a_wing_and_a_flap_that_meet_are_one_section():
    one = _flapped([Surface("wing", (0, 0, 0), 2.0, (0, 6, 0), 2.0, 8, 4)])
    two = _flapped([Surface("flap", (1.5, 0, 0), 0.5, (1.5, 6, 0), 0.5, 2, 4),
                    Surface("wing", (0, 0, 0), 1.5, (0, 6, 0), 1.5, 6, 4)])
    k = [0.0, 0.2, 1.0]
    ref = strip_mesh_table(*one[:2], 0.3, 1.0, k, strips=mesh_strips(*one[:2], np.where(one[2], 1.5, np.nan)))
    for st in (mesh_strips(*two[:2]), mesh_strips(*one[:2], parts=one[2].astype(int))):    # surfaces; FE parts
        assert len(st["boxes"]) == 4 and np.allclose(st["x_hinge"], 1.5) and st["bend"].max() < 1e-9
        m = two[:2] if st["boxes"][0][0] != 0 else one[:2]
        np.testing.assert_allclose(strip_mesh_table(*m, 0.3, 1.0, k, strips=st).Q, ref.Q, atol=1e-9 * np.abs(ref.Q).max())
    # a wing cut into two surfaces that move as one has no hinge; other span divisions are reported, not joined
    rigid = AeroModes(*(a[:, :2] for a in (two[1].h_c, two[1].hx_c, two[1].h_f)), ["heave", "pitch"])
    assert np.isnan(mesh_strips(two[0], rigid)["x_hinge"]).all()
    bad = _flapped([Surface("wing", (0, 0, 0), 1.5, (0, 6, 0), 1.5, 6, 4),
                    Surface("flap", (1.5, 0, 0), 0.5, (1.5, 6, 0), 0.5, 2, 5)])
    assert [tuple(bad[0].surfaces[i].name for i in p) for p in mesh_strips(*bad[:2])["apart"]] == [("wing", "flap")]
    tail = _flapped([Surface("wing", (0, 0, 0), 1.5, (0, 6, 0), 1.5, 6, 4),
                     Surface("tail", (4, 0, 0), 0.5, (4, 2, 0), 0.5, 2, 3)])
    st = mesh_strips(*tail[:2])
    assert len(st["boxes"]) == 7 and not st["apart"]


def test_strip_theory_finds_the_flap_of_an_fe_model(tmp_path):
    """The flap of the deck hangs on a hinge line, no controlN: before, its rotation was smeared over the chord and
    the free-play flutter vanished (the DLM gives 47.2 m/s)."""
    cfg = ROOT / "configs/freeplay/ex10/config_wing_flap_harmonic_balance.txt"
    run_config(cfg, output_dir=tmp_path / "o", verbose=False,
               overrides={"aero_method": "strip", "plots": False, "tm_velocities": "85", "lco_harmonics": 1,
                          "velocities": [40.0, 80.0, 5]})
    r = read_result(tmp_path / "o" / "results.txt")
    s = r["summary"]
    assert r["error"] is None and s["strip_control_strips"] == s["strip_count"] == 12
    assert s["V_f_gap"] == pytest.approx(47.2, rel=0.12)
    assert {x["kind"] for x in s["time_marching"]} == {"growing"}
