"""Guyan reduction of a Nastran deck to its ASET / OMIT analysis set (key nastran_reduction)."""
import warnings

import numpy as np
import pytest

from flaap.io import nastran_fe as NF
from flaap.launcher import parse_text, resolve

N = 9                                                              # grids 1..9 of a clamped bar, L = 2 m
BAR = ([f"GRID,{i},,{0.25 * (i - 1):.4f},0.0,0.0" for i in range(1, N + 1)]
       + [f"CBAR,{i},1,{i},{i + 1},0.,0.,1." for i in range(1, N)]
       + ["PBAR,1,1,4e-4,2e-8,5e-8,3e-8", "MAT1,1,70e9,,0.3,2700.", "SPC1,1,123456,1", "PARAM,COUPMASS,1",
          "FORCE,7,5,0,1.0,0.,0.,3.0", "FORCE,7,9,0,1.0,0.,0.,1.0"])


def _deck(tmp_path, extra, name="d.bdf"):
    p = tmp_path / name
    p.write_text("\n".join(BAR + extra) + "\nENDDATA\n", encoding="utf-8")
    return str(p)


def _fe(tmp_path, extra, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return NF.build_nastran_fe(_deck(tmp_path, extra), spc=1, **kw)


def test_reduced_matrices_are_the_static_condensation(tmp_path):
    fe = _fe(tmp_path, ["ASET1,35,3,5,7,9"], reduction="guyan")
    assert fe.info["reduction"] == {"n_aset": 8, "n_omit": 40, "n_outside": 0}
    K, M, _ = (np.asarray(x.todense()) for x in fe.reduced())
    a = fe.aset
    o = np.setdiff1d(np.arange(K.shape[0]), a)
    G = -np.linalg.solve(K[np.ix_(o, o)], K[np.ix_(o, a)])
    Ka, Ma, Ta = fe.guyan()
    np.testing.assert_allclose(Ka, K[np.ix_(a, a)] + K[np.ix_(a, o)] @ G, rtol=1e-8, atol=1e-8 * np.abs(Ka).max())
    ref = M[np.ix_(a, a)] + M[np.ix_(a, o)] @ G + G.T @ M[np.ix_(o, a)] + G.T @ M[np.ix_(o, o)] @ G
    np.testing.assert_allclose(Ma, ref, rtol=1e-8, atol=1e-10 * np.abs(Ma).max())
    # the inverse of the reduced stiffness is the flexibility of the full model at the analysis set
    np.testing.assert_allclose(np.linalg.inv(Ka), np.linalg.inv(K)[np.ix_(a, a)], rtol=1e-6)


def test_frequencies_lie_above_the_full_model_and_converge(tmp_path):
    full = _fe(tmp_path, []).modes(3).freq_hz
    coarse = _fe(tmp_path, ["ASET1,35,5,9"], reduction="guyan").modes(2).freq_hz
    fine = _fe(tmp_path, ["ASET1,35,3,5,7,9"], reduction="guyan").modes(3).freq_hz
    # the bar has bending modes in z and y; the set holds z and its slope only
    z_full = _fe(tmp_path, ["SPC1,1,1246,2,THRU,9"]).modes(3).freq_hz
    assert (coarse >= z_full[:2] * (1 - 1e-9)).all() and (fine >= z_full * (1 - 1e-9)).all()
    assert fine[0] == pytest.approx(z_full[0], rel=1e-4) and fine[2] == pytest.approx(z_full[2], rel=1e-2)
    assert fine[1] - z_full[1] < coarse[1] - z_full[1]
    assert full.min() <= z_full[0] * (1 + 1e-9)


def test_omit_is_the_complement_of_aset(tmp_path):
    a = _fe(tmp_path, ["ASET1,123456,3,5,7,9"], reduction="guyan")
    o = _fe(tmp_path, ["OMIT1,123456,2,4,6,8"], reduction="guyan")
    np.testing.assert_array_equal(a.aset, o.aset)
    b = _fe(tmp_path, ["ASET,3,123456,5,123456,7,123456,9,123456"], reduction="guyan")
    np.testing.assert_array_equal(a.aset, b.aset)
    t = _fe(tmp_path, ["ASET1,3,1,THRU,9"], reduction="guyan")          # grid 1 is clamped: outside the set
    assert t.info["reduction"]["n_aset"] == 8 and t.info["reduction"]["n_outside"] == 1


def test_statics_are_unchanged_and_full_set_gives_full_modes(tmp_path):
    fe = _fe(tmp_path, ["ASET1,3,9"], reduction="guyan")
    ref = _fe(tmp_path, [])
    np.testing.assert_allclose(fe.static(sid=7), ref.static(sid=7), rtol=1e-12)
    allset = _fe(tmp_path, ["ASET1,123456,2,THRU,9"], reduction="guyan")
    np.testing.assert_allclose(allset.modes(6).freq_hz, ref.modes(6).freq_hz, rtol=1e-8)


def test_shapes_have_unit_mass_and_cover_every_grid(tmp_path):
    fe = _fe(tmp_path, ["ASET1,35,3,5,7,9"], reduction="guyan")
    mm = fe.modes(3)
    P = mm.shapes.reshape(fe.ndof, -1)
    np.testing.assert_allclose(P.T @ (fe.M @ P), np.eye(3), atol=1e-9)
    np.testing.assert_allclose(np.diag(P.T @ (fe.K @ P)), mm.omega ** 2, rtol=1e-7)
    assert (np.abs(mm.shapes[1:, 2, 0]) > 0).all()


@pytest.mark.parametrize("cards, text", [
    (["SUPORT,9,3"], "no ASET / OMIT card"), (["ASET1,3,1"], "no free DOF"),
    (["ASET1,3,9", "OMIT1,3,9"], "both an ASET"), (["ASET1,3,9", "QSET1,0,101,THRU,104"], "QSET"),
    (["ASET1,3,2,THRU,4,9"], "THRU")])
def test_unusable_cards_stop_with_a_reason(tmp_path, cards, text):
    with pytest.raises(NF.NastranCardError, match=text):
        _fe(tmp_path, cards, reduction="guyan")


def test_launcher_entry_and_default_notice(tmp_path):
    path = _deck(tmp_path, ["ASET1,35,3,5,7,9"])
    with pytest.warns(Warning, match="nastran_reduction guyan"):
        NF.fe_modal_model(path, nmodes=3, spc=1)
    log = []
    mm, fe = NF.fe_modal_model(path, nmodes=3, spc=1, reduction="guyan", log=log.append)
    assert mm.nodes.shape[0] == N and any("8 DOFs kept, 40 omitted" in s for s in log)


def test_preflight_needs_the_cards(tmp_path):
    def codes(extra):
        _deck(tmp_path, extra)
        pc = parse_text("model modal\nstructure nastran\nstructure_file d.bdf\nnmodes 3\nnastran_reduction guyan\n",
                        source=tmp_path / "c.txt")
        return [d.code for d in resolve(pc)[1].diagnostics if d.severity.name == "ERROR"]
    assert codes([]) == ["CFG-NASTRAN-003"]
    assert codes(["ASET1,3,9"]) == []
