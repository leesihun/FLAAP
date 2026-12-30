"""Viscous damper elements of a Nastran deck solved by FLAAP (CDAMP1 / CDAMP2 + PDAMP, CVISC + PVISC, PBUSH B):
physical B matrix, its modal projection B_hh = Phi^T B Phi (ModalModel.viscous, added to C()), and the HA145A deck
of validation/117 (they were skipped before 2026-12-22)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io import nastran_fe as NF
from flaap.structures.modal import ModalModel


def _deck(tmp_path, lines, name="d.bdf"):
    p = tmp_path / name
    p.write_text("\n".join(lines) + "\nENDDATA\n", encoding="utf-8")
    return str(p)


BASE = ["GRID,1,,0.0,0.0,0.0,,123456", "GRID,2,,1.0,0.0,0.0,,1456", "GRID,3,,2.0,0.0,0.0,,1456",
        "CELAS2,11,1000.0,2,3", "CELAS2,12,400.0,3,3,2,3", "CELAS2,13,2000.0,2,2", "CELAS2,14,700.0,3,2",
        "CELAS2,15,50.0,2,5", "CELAS2,16,50.0,3,5", "CELAS2,17,10.0,2,6", "CELAS2,18,10.0,3,6",
        "CONM2,21,2,,2.0", "CONM2,22,3,,1.5"]


def test_cdamp_cvisc_pbush_b_matrix(tmp_path):
    lines = BASE + ["CDAMP2,31,3.0,2,3", "CDAMP1,32,7,3,3,2,3", "PDAMP,7,0.5",
                    "CVISC,33,8,2,3", "PVISC,8,0.25,0.125",
                    "CBUSH,34,9,2,,,,,0", "PBUSH,9,K,0.,0.,0.,0.,0.,0.", ",,B,0.,0.1,0.,0.,0.,0."]
    fe = NF.build_nastran_fe(_deck(tmp_path, lines), spc=0)
    assert fe.info["dampers"] == {"PBUSH B": 1, "CDAMP2": 1, "CDAMP1": 1, "CVISC": 1}
    B = fe.B.toarray()
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    z2, z3 = 6 * lut[2] + 2, 6 * lut[3] + 2
    assert B[z2, z2] == pytest.approx(3.5) and B[z3, z3] == pytest.approx(0.5)      # grounded 3 + relative 0.5
    assert B[z2, z3] == pytest.approx(-0.5)
    x2, x3 = 6 * lut[2], 6 * lut[3]                                                   # CVISC CE along G1 -> G2
    assert B[x2, x2] == pytest.approx(0.25) and B[x2, x3] == pytest.approx(-0.25)
    r2, r3 = 6 * lut[2] + 3, 6 * lut[3] + 3                                           # CVISC CR about the axis
    assert B[r2, r3] == pytest.approx(-0.125)
    y2 = 6 * lut[2] + 1                                                               # grounded CBUSH B2
    assert B[y2, y2] == pytest.approx(0.1)
    np.testing.assert_allclose(B, B.T)


def test_modal_projection_and_C(tmp_path):
    lines = BASE + ["CDAMP2,31,3.0,2,3", "CDAMP2,32,0.5,3,3,2,3"]
    path = _deck(tmp_path, lines)
    mm, fe = NF.fe_modal_model(path, nmodes=4, spc=0, mass_scale=2.0, length_scale=0.5)
    full = fe.modes(10)
    keep = [int(lab.replace("mode", "")) - 1 for lab in mm.labels]
    Phi = full.shapes[:, :, keep].reshape(fe.ndof, -1)
    ref = Phi.T @ fe.B.toarray() @ Phi * 2.0 * 0.5 ** 2                  # generalized like the masses
    np.testing.assert_allclose(mm.viscous, ref, rtol=1e-10, atol=1e-14)
    assert np.abs(ref - np.diag(np.diag(ref))).max() > 1e-3 * np.abs(ref).max()   # really coupled
    mm.damping[:] = 0.02
    np.testing.assert_allclose(mm.C(), np.diag(2 * 0.02 * mm.omega * mm.gen_mass) + ref, rtol=1e-12)
    sub = mm.select([1, 0])
    np.testing.assert_allclose(sub.viscous, ref[np.ix_([1, 0], [1, 0])])
    off, _ = NF.fe_modal_model(path, nmodes=4, spc=0, dampers=False)
    assert off.viscous is None and np.all(off.C() == 0)


def test_single_dof_damper_gives_its_damping_ratio(tmp_path):
    """One DOF, k = 1000, m = 2.5, CDAMP2 b = 3: zeta = b / (2 sqrt(k m)) exactly as B_hh / (2 w m)."""
    lines = ["GRID,1,,0.0,0.0,0.0,,123456", "GRID,2,,1.0,0.0,0.0,,12456", "CELAS2,1,1000.0,2,3",
             "CONM2,2,2,,2.5", "CDAMP2,3,3.0,2,3"]
    mm, _ = NF.fe_modal_model(_deck(tmp_path, lines), nmodes=1, spc=0)
    zeta = mm.C()[0, 0] / (2 * mm.omega[0] * mm.gen_mass[0])
    assert zeta == pytest.approx(3.0 / (2 * np.sqrt(1000.0 * 2.5)), rel=1e-10)


def test_scalar_point_damper_left_out_with_warning(tmp_path):
    from flaap.notices import FlaapWarning
    lines = BASE + ["CDAMP4,41,2.0,101,102", "CDAMP2,42,1.0,2,0,103"]
    with pytest.warns(FlaapWarning, match="dampers left out"):
        fe = NF.build_nastran_fe(_deck(tmp_path, lines), spc=0)
    assert fe.B is None


def test_modalmodel_without_dampers_is_unchanged():
    mm = ModalModel(np.zeros((1, 3)), np.ones((1, 6, 2)), np.array([2.0, 3.0]), np.array([1.0, 2.0]),
                    np.array([0.01, 0.02]))
    np.testing.assert_allclose(mm.C(), np.diag([2 * 0.01 * 2.0, 2 * 0.02 * 3.0 * 2.0]))
    assert mm.viscous is None and mm.select([1]).viscous is None


_HA145A = (Path(__file__).resolve().parents[1] / "validation" / "117_flutter_3dof_airfoil_fuselage_ha145a" / "input"
           / "ha145a.bdf")


@pytest.mark.skipif(not _HA145A.exists(), reason="validation/117 deck not present")
def test_ha145a_dampers_modal_matrix():
    """CDAMP2 123 (0.40341, airfoil - fuselage plunge) and 125 (2.2692, pitch to ground): B_ii / (2 w_i m_i) of
    the two elastic modes 0.0211 / 0.0152 (README of validation/117) and a coupling term; rigid plunge undamped."""
    mm, fe = NF.fe_modal_model(str(_HA145A), nmodes=2, rigid=True, unsupported="ignore")
    B = mm.viscous
    z = np.diag(B)[1:] / (2 * mm.omega[1:] * mm.gen_mass[1:])
    np.testing.assert_allclose(z, [0.02112, 0.01525], atol=5e-5)
    assert abs(B[0, 0]) < 1e-12 * B[1, 1] and abs(B[1, 2]) > 0.05 * np.sqrt(B[1, 1] * B[2, 2])
