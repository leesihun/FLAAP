"""Ground vibration test: correlation, model updating, deck factors, measured frequencies."""
from pathlib import Path

import numpy as np
import pytest

from flaap import gvt as G
from flaap.errors import InputError
from flaap.io.results_txt import read_result
from flaap.launcher.builder import build_structure

ROOT = Path(__file__).resolve().parents[1]
BEAM = {"structure": "beam", "beam_span": 6.0, "beam_chord": 1.8, "beam_ei": 9.77e6, "beam_gj": 0.99e6,
        "beam_mass": 35.7, "beam_inertia": 8.64, "beam_ea": 0.33, "beam_cg": 0.43, "nmodes": 6}
DECK = {"structure": "nastran", "structure_file": str(ROOT / "configs/flutter/ex5/plate_free_free.bdf"), "nmodes": 5}


def quiet(*_):
    return None


def modal(v):
    return build_structure(v, ROOT, quiet)[0]


def run(tmp_path, text, name="case"):
    from flaap.launcher import run_config
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(text + f"\noutput_dir {(tmp_path / name).as_posix()}\nplots false\nverbose false\n", encoding="utf-8")
    run_config(str(cfg))
    return tmp_path / name


def check(text):
    from flaap.launcher import parse_text, resolve
    return [d for d in resolve(parse_text(text))[1].diagnostics if d.severity.name == "ERROR"]


def test_mac_scale_and_sign_free():
    a = np.random.default_rng(0).standard_normal((12, 3, 3))
    M = G.mac_matrix(a, a * np.array([2.0, -3.0, 0.1]))
    assert np.allclose(np.diag(M), 1.0) and M.max() <= 1 + 1e-12


def test_pairs_follow_shape_not_order():
    M = np.array([[0.1, 0.9, 0.0], [0.95, 0.2, 0.0], [0.0, 0.1, 0.3]])
    assert G.pair_modes(M, 0.5) == [(0, 1), (1, 0)]


def test_sensor_offset_uses_rotation():
    nodes, sh = np.zeros((1, 3)), np.zeros((1, 6, 1))
    sh[0, 4, 0] = 0.1                                       # nose-up rotation about y
    u, _, d = G.sensor_shapes(nodes, sh, [[0.5, 0.0, 0.0]])
    assert u[0, 2, 0] == pytest.approx(-0.05) and d[0] == pytest.approx(0.5)


def test_correlation_in_rotated_sensor_axes():
    m = modal(BEAM)
    from flaap.structures.transform import rotation_matrix
    Q = rotation_matrix("z", 90.0)
    order = [2, 0, 1]
    t = G.TestModes(m.nodes, np.einsum("ji,pjm->pim", Q, m.shapes[:, :3, order]), m.freq_hz[order], Q=Q)
    c = G.correlate(t, m.nodes, m.shapes, m.freq_hz)
    assert c.pairs == [(0, 2), (1, 0), (2, 1)]
    assert np.allclose([c.mac[p] for p in c.pairs], 1.0) and np.allclose(c.error, 0.0)


def test_far_point_stops():
    m = modal(BEAM)
    t = G.TestModes(m.nodes * 1000.0, m.shapes[:, :3, :2], m.freq_hz[:2])
    with pytest.raises(InputError):
        G.correlate(t, m.nodes, m.shapes, m.freq_hz, max_distance=0.1)


@pytest.mark.parametrize("base,truth", [
    (BEAM, {"beam_ei": 9.77e6 * 1.2, "beam_gj": 0.99e6 * 0.85}),
    ({**BEAM}, {"beam_gj": 0.99e6 * 1.3, "beam_inertia": 8.64 * 1.0}),
])
def test_update_recovers_beam(base, truth):
    names = list(truth)
    m = modal({**base, **truth})
    t = G.TestModes(m.nodes, m.shapes[:, :3, :4], m.freq_hz[:4])

    def shape_mac(x):
        c = G.correlate(t, x.nodes, x.shapes, x.freq_hz)
        return c.freq_fe, c.mac
    r = G.update_parameters(lambda p: modal({**base, **dict(zip(names, p))}), names, [base[n] for n in names],
                            t.freq_hz, shape_mac, regularization=1e-4)
    assert np.allclose(r.freq, r.targets, rtol=1e-3)
    if "beam_ei" in truth:
        assert np.allclose(r.p, list(truth.values()), rtol=5e-3)
        assert not r.at_limit and not r.weak and not r.inseparable


def test_stiffness_and_mass_are_not_separable():
    m0 = modal(BEAM)
    t = G.TestModes(m0.nodes, m0.shapes[:, :3, :3], m0.freq_hz[:3] * 1.05)

    def shape_mac(x):
        c = G.correlate(t, x.nodes, x.shapes, x.freq_hz)
        return c.freq_fe, c.mac
    names = ["ei_gj", "mass", "nothing"]

    def build(p):
        return modal({**BEAM, "beam_ei": 9.77e6 * p[0], "beam_gj": 0.99e6 * p[0], "beam_mass": 35.7 * p[1],
                      "beam_inertia": 8.64 * p[1]})
    r = G.update_parameters(build, names, [1.0, 1.0, 1.0], t.freq_hz, shape_mac)
    assert r.weak == ["nothing"] and r.inseparable == ["ei_gj", "mass"]


def test_deck_factors_scale_frequencies():
    f0 = modal(DECK).freq_hz
    assert np.allclose(modal({**DECK, "fe_factors": ["E:1", 1.21]}).freq_hz, 1.1 * f0, rtol=1e-6)
    assert np.allclose(modal({**DECK, "fe_factors": ["RHO:1", 1.21, "M:5000", 1.21]}).freq_hz, f0 / 1.1, rtol=1e-6)
    with pytest.raises(InputError, match="no such item"):
        modal({**DECK, "fe_factors": ["E:99", 1.1]})


def test_measured_frequencies_equal_the_agard_option():
    from flaap.models.agard445 import EXPERIMENT_FREQ_HZ as F
    a = modal({"structure": "agard445", "nmodes": 5, "experimental_frequencies": True})
    pairs = [x for i, f in enumerate(F[:4]) for x in (i + 1, float(f))]
    b = modal({"structure": "agard445", "nmodes": 5, "measured_frequencies": pairs})
    assert np.allclose(a.omega, b.omega, rtol=1e-12) and np.allclose(a.gen_mass, b.gen_mass)
    with pytest.raises(InputError):
        modal({"structure": "agard445", "nmodes": 3, "measured_frequencies": [7, 10.0]})


def test_example_correlation_and_update(tmp_path):
    src = (ROOT / "configs/modal/ex16/gvt_sample.unv").as_posix()
    text = "\n".join(l for l in (ROOT / "configs/modal/ex17/config_gvt_update.txt").read_text(encoding="utf-8").splitlines()
                     if not l.startswith(("output_dir", "test_modes_file"))) + f"\ntest_modes_file {src}"
    d = read_result(run(tmp_path, text) / "gvt.txt")
    p = {r["name"]: r["updated"] for r in d["parameters"]}
    assert p["young"] == pytest.approx(65e9, rel=0.03) and p["clamp_spring"] == pytest.approx(9000, rel=0.2)
    assert [r["model_mode"] for r in d["pairs"]] == [1, 2, 3, 4, 5]
    assert d["pairs"][2]["test_damping"] == pytest.approx(0.010)
    assert max(abs(r["error_percent"]) for r in d["pairs"]) < 0.5 < max(abs(r["start_error_percent"]) for r in d["pairs"])
    # the fitted lines reproduce the frequencies of the update in an ordinary modal run
    fitted = (tmp_path / "case" / "updated_structure.txt").read_text(encoding="utf-8")
    keep = [l for l in text.splitlines() if not l.startswith(("mode ", "test_", "update_", "young", "clamp_spring"))]
    e = read_result(run(tmp_path, "\n".join(keep) + "\nmode analysis\n" + fitted, "again") / "modes.txt")
    assert np.allclose(e["freq_hz"][:5], [r["model_hz"] for r in d["pairs"]], rtol=1e-4)


def test_update_of_a_deck_to_listed_frequencies(tmp_path):
    f = modal({**DECK, "fe_factors": ["E:1", 1.10]}).freq_hz
    text = (f"model modal\nmode update\nstructure nastran\nstructure_file {DECK['structure_file']}\nnmodes 5\n"
            f"measured_frequencies 1, {f[0]:.6f}, 2, {f[1]:.6f}, 3, {f[2]:.6f}\nfe_factors T:1, 1.0\n"
            "update_parameters E:1")
    out = run(tmp_path, text)
    d = read_result(out / "gvt.txt")
    assert d["parameters"][0]["updated"] == pytest.approx(1.10, rel=2e-3)
    assert "fe_factors T:1, 1, E:1, 1.1" in (out / "updated_structure.txt").read_text(encoding="utf-8").replace("1.09", "1.1")


@pytest.mark.parametrize("text,field", [
    ("mode correlation\nstructure goland", "test_modes_file"),
    ("mode update\nstructure goland\nmeasured_frequencies 1, 7.0\nupdate_parameters beam_ei", "structure"),
    ("mode update\nstructure plate\nmeasured_frequencies 1, 7.0", "update_parameters"),
    ("mode update\nstructure plate\nmeasured_frequencies 1, 7.0\nupdate_parameters beam_ei", "update_parameters"),
    ("mode analysis\nstructure goland\nmeasured_frequencies 1, 7.0, 2", "measured_frequencies"),
])
def test_preflight_names_the_field(text, field):
    errs = check("model modal\n" + text)
    assert field in [d.field for d in errs], [d.message for d in errs]


def test_deck_factors_on_another_structure_are_reported():
    from flaap.launcher import parse_text, resolve
    _, rep = resolve(parse_text("model modal\nmode analysis\nstructure goland\nfe_factors E:1, 1.1"))
    assert [d.code for d in rep.diagnostics if d.field == "fe_factors"] == ["CFG-KEY-002"]


# ------------------------------------------------------------- rotations in the MAC, degenerate (subspace) pairs
def _line_beam():
    """Six nodes on the x axis; modes: bending z, bending y (same frequency: degenerate), torsion (rx only)."""
    x = np.linspace(0.0, 5.0, 6)
    nodes = np.c_[x, np.zeros(6), np.zeros(6)]
    s = (x / 5.0) ** 2
    sh = np.zeros((6, 6, 3))
    sh[:, 2, 0], sh[:, 4, 0] = s, -2 * x / 25.0                       # bending about y (uz, ry)
    sh[:, 1, 1], sh[:, 5, 1] = s, 2 * x / 25.0                        # bending about z (uy, rz), same frequency
    sh[:, 3, 2] = x / 5.0                                             # torsion: rotation about the axis only
    return nodes, sh, np.array([10.0, 10.0, 31.0])


def test_rotations_join_the_mac_and_pair_a_torsion_mode():
    nodes, sh, f = _line_beam()
    rot = np.array([[np.cos(.3), -np.sin(.3)], [np.sin(.3), np.cos(.3)]])
    t = sh.copy()
    t[:, [1, 2], :2] = t[:, [1, 2], :2] @ rot.T                       # test: another basis of the degenerate plane
    t[:, [4, 5], :2] = t[:, [4, 5], :2] @ rot.T
    test = G.TestModes(nodes, t[:, :3], f, rotations=t[:, 3:])
    c = G.correlate(test, nodes, sh, f, 0.9)
    assert c.rotations and len(c.pairs) == 3 and dict(c.pairs)[2] == 2     # torsion has a shape now
    assert all(c.mac_of_pair(i, j) > 0.999 for i, j in c.pairs)
    assert c.subspaces and c.subspaces[0]["test"] == [0, 1] and min(c.subspaces[0]["cos2"]) > 0.999
    assert c.pair_kind[0] == c.pair_kind[1] == "subspace 1+2"
    tr = G.correlate(test, nodes, sh, f, 0.9, dofs="translations")    # translations only: torsion has no shape
    assert 2 not in dict(tr.pairs) and not tr.rotations


def test_translation_only_test_data_give_the_old_result():
    nodes, sh, f = _line_beam()
    f2 = np.array([10.0, 12.0, 31.0])                                 # no degenerate group
    for rotations in (None, np.zeros((6, 3, 3))):                     # no rotations / rotation columns all zero
        test = G.TestModes(nodes, sh[:, :3] + 0.01 * np.sin(np.arange(54)).reshape(6, 3, 3), f2, rotations=rotations)
        c = G.correlate(test, nodes, sh, f2, 0.5)
        old = G.mac_matrix(test.shapes, G.sensor_shapes(nodes, sh, test.points)[0], test.measured)
        np.testing.assert_array_equal(c.mac, old)
        assert c.pairs == G.pair_modes(old, 0.5) and not c.rotations and not c.subspaces


@pytest.mark.parametrize("case, n_old", [("cofe_beam", 9), ("pyn_beam_modes", 3)])
def test_validation_beams_pair_every_mode(tmp_path, case, n_old):
    """validation/01: Nastran eigenvectors (with rotations) of a beam on one line against FLAAP's FE of the deck:
    before, the torsion mode (cofe 1507 Hz) and most degenerate pairs (pyn) were not paired (9 and 3 of 10)."""
    cfg = ROOT / "validation/01_modal_fe_vs_nastran/input" / f"config_{case}_corr.txt"
    if not cfg.exists():
        pytest.skip("validation/01 inputs not present")
    from flaap.launcher import run_config
    run_config(str(cfg), output_dir=str(tmp_path / "o"), verbose=False)
    from flaap.io.results_txt import read_txt
    d = read_txt(tmp_path / "o" / "gvt.txt")
    rows = d["tables"]["pairs"]["rows"]
    assert len(rows) == 10 and all(r[2] == r[2] and r[2] is not None for r in rows)    # every test mode paired
    assert d["values"]["mac_dofs"] == "translations and rotations"
