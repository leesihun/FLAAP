"""Regression tests of the 2026-12-14 trim fixes (validation/research/run_2026-12-14/fix_trim).

1. A jig shape (incidence / twist / camber, DMI W2GJ) is not applied on an antisymmetric half model (Nastran
   SOL 144 drops W2GJ in an antisymmetric subcase: REF.COEFF 0 in the aerobeam f06).
2. Restrained (and unrestrained) derivatives of a free-free FE model come from the direct static solution with
   the support held: independent of nmodes and equal to the derivatives of the same deck clamped at the support.
3. aero_deck_trim maps URDDi along the deck's AEROS RCSID axes and states the mapping when the RCSID is not
   x forward / z down (fix_urdd3; replaces the earlier sign warning).
"""
import types
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config

ROOT = Path(__file__).resolve().parents[1]
AEROBEAM = ROOT / "validation" / "43_trim_ha200ad_aerobeam_nx" / "input" / "aerobeam_sym.bdf"


# ------------------------------------------------------------------------------------------- 1. jig shape
def test_jig_dropped_on_antisymmetric_half_model():
    from flaap.launcher.trim_routes import jig_dropped, jig_w0
    slope = np.array([0.0, 0.01, 0.02, 0.0])
    sym = types.SimpleNamespace(jig_slope=slope, n=4, symmetry="symmetric")
    anti = types.SimpleNamespace(jig_slope=slope, n=4, symmetry="antisymmetric")
    flat = types.SimpleNamespace(jig_slope=np.zeros(4), n=4, symmetry="antisymmetric")
    assert np.allclose(jig_w0(sym), -slope)
    notes = []
    assert jig_w0(anti, log=notes.append) is None
    assert notes and "antisymmetric" in notes[0]
    assert jig_dropped(anti) and not jig_dropped(sym) and not jig_dropped(flat)


# ------------------------------------------------------------------------------- 2. restrained derivatives
def _cfg(tmp_path, name, deck, extra="", velocity=306.28):
    p = tmp_path / f"{name}.txt"
    p.write_text(f"""model trim
mode derivatives
structure nastran
structure_file {deck.as_posix()}
units ft_slug_s
aero_deck {deck.as_posix()}
unsupported_cards ignore
mach 0.9
density 1.225
velocity {velocity}
plots false
{extra}
""", encoding="utf-8")
    return p


def _deriv(tmp_path, name, deck, extra="", velocity=306.28):
    out = tmp_path / name
    run_config(_cfg(tmp_path, name, deck, extra, velocity), output_dir=out, verbose=False)
    r = read_result(out / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return r["summary"]


@pytest.mark.skipif(not AEROBEAM.exists(), reason="validation/43 aerobeam deck not in the repo")
def test_restrained_derivatives_direct_static(tmp_path):
    free = "rigid_body_axes plunge, pitch\nrigid_modes true"
    s4 = _deriv(tmp_path, "n4", AEROBEAM, free + "\nnmodes 4")
    s10 = _deriv(tmp_path, "n10", AEROBEAM, free + "\nnmodes 10")
    # the same deck held at the support (grid 90, z and pitch: the DOFs FLAAP holds) - a clamped model
    text = AEROBEAM.read_text(encoding="utf-8")
    clamped = tmp_path / "aerobeam_clamped.bdf"
    clamped.write_text(text.replace("SPC1    101     1246    90", "SPC1    101     123456  90"), encoding="utf-8")
    assert clamped.read_text(encoding="utf-8") != text
    sc = _deriv(tmp_path, "clamped", clamped, "nmodes 27")         # all 27 finite modes: exact
    assert s10["derivative_basis"] == "direct static (FE, support held)"
    for key in ("CL_alpha", "Cm_alpha", "CL_pitch_rate", "Cm_pitch_rate", "CL_elev", "Cm_elev"):
        r4, r10 = s4["derivatives_restrained"][key], s10["derivatives_restrained"][key]
        assert r4 == pytest.approx(r10, rel=1e-6)                       # no modal truncation
        assert r10 == pytest.approx(sc["derivatives_restrained"][key], rel=1e-5)
        assert s4["derivatives_unrestrained"][key] == pytest.approx(s10["derivatives_unrestrained"][key], rel=1e-6)
    assert s10["intercepts_restrained"]["CL0"] == pytest.approx(sc["intercepts_restrained"]["CL0"], rel=1e-5)
    # NX Nastran (validation/43 input/reference_aerobeam_nx_f06.txt): restrained CL_alpha 2.960280, unrestrained
    # 3.525197 - FLAAP's FE differs from NX's only slightly
    assert s10["derivatives_restrained"]["CL_alpha"] == pytest.approx(2.960280, rel=0.01)
    assert s10["derivatives_unrestrained"]["CL_alpha"] == pytest.approx(3.525197, rel=0.01)
    assert s10.get("restrained_valid", True) is not False


@pytest.mark.skipif(not AEROBEAM.exists(), reason="validation/43 aerobeam deck not in the repo")
def test_modal_restrained_flagged_below_divergence(tmp_path, monkeypatch):
    """Without the spline load space the restrained set is a modal Ritz value: flagged with a convergence note,
    and invalid when its divergence q is below the flight q (here V = 700 m/s, q ~ 300 kPa)."""
    import flaap.nodal_loads as NL

    def no_transfer(case, *a, **k):
        raise ValueError("test: no spline load space")
    monkeypatch.setattr(NL, "force_transfer", no_transfer)
    s = _deriv(tmp_path, "modal", AEROBEAM, "rigid_body_axes plunge, pitch\nrigid_modes true", velocity=700.0)
    assert s["derivative_basis"] == "free-free modes + support-held attachment shapes"
    assert "modal" in s["restrained_method"]
    assert s["q_divergence_restrained"] < s["q"]
    assert s["restrained_valid"] is False


# ------------------------------------------------------------------------------------------- 3. RCSID check
def test_rcsid_mapping_notice():
    """URDDi are mapped along the AEROS RCSID axes (fix_urdd3); a non-standard RCSID gets a notice of the mapping."""
    from flaap.io.nastran_aero import read_aero_deck, trim_equivalents
    from flaap.launcher.trim_routes import _rcsid_mapping_notice
    dc3 = ROOT / "validation" / "42_trim_complex_dc3_sol144" / "input" / "dc3_aero_trim.bdf"
    ha = ROOT / "validation" / "40_trim_static_ha144a_sol144" / "input" / "ha144a.bdf"
    if not (dc3.exists() and ha.exists()):
        pytest.skip("validation decks not in the repo")

    class Out:
        def __init__(self):
            self.summary, self.lines = {}, []

        def log(self, *a):
            self.lines.append(" ".join(map(str, a)))

    o = Out()
    t = {e["trim"]: e for e in trim_equivalents(read_aero_deck(str(ha)))}[1]
    _rcsid_mapping_notice(o, t)                                # RCSID 100: x forward, z down
    assert "aero_deck_trim_rcsid_mapping" not in o.summary and t["keys"]["nz"] == 1.0
    o = Out()
    t = {e["trim"]: e for e in trim_equivalents(read_aero_deck(str(dc3)))}[1]
    _rcsid_mapping_notice(o, t)                                # RCSID 0 = basic: z up
    assert "nz = +URDD3" in o.summary["aero_deck_trim_rcsid_mapping"] and t["keys"]["nz"] == 1.0


def test_isolated_autospc_does_not_mask_actual_constraint_or_mpc():
    from scipy import sparse
    from flaap.restrained import _inactive_basic_rows
    # 0 retained, 1 isolated automatic constraint, 2 explicit SPC, 3 has
    # stiffness, 4 shared by an MPC, 5 dependent. Only coordinate 1 qualifies.
    T = sparse.eye(6,5,format="lil")
    T[5,4]=1.
    fe = types.SimpleNamespace(T=T.tocsr(),ind_dofs=np.arange(5),
        spc_dofs=np.array([2]), free=np.array([0]),
        K=sparse.diags([1,0,0,1.e-16,0,0],format="csr"))
    np.testing.assert_array_equal(_inactive_basic_rows(fe,fe.T[:,fe.free]),
                                  [False,True,False,False,False,False])
    fe.free=np.array([0,1,3,4])
    assert not _inactive_basic_rows(fe,fe.T[:,fe.free]).any()


@pytest.mark.skipif(not AEROBEAM.exists(), reason="aerobeam deck not installed")
def test_direct_derivative_divergence_flags_and_sweep(tmp_path,monkeypatch):
    import flaap.trim as trim
    # The restrained case crosses between samples. The free case stays below divergence.
    roots=iter([50000.,500000.])
    monkeypatch.setattr(trim,"divergence",lambda *a,**k:next(roots))
    s=_deriv(tmp_path,"direct_flags",AEROBEAM,
             "rigid_body_axes plunge, pitch\nrigid_modes true\nvelocities 100,400,4",velocity=320.)
    assert s["derivative_basis"]=="direct static (FE, support held)"
    assert s["restrained_valid"] is False and s["unrestrained_valid"] is True
    detail=read_result(tmp_path/"direct_flags"/"derivatives.txt")
    assert detail["valid"]=={"restrained":False,"unrestrained":True}
    assert all(r["restrained_valid"] == (r["q"] < 50000.) for r in detail["sweep"])
    assert all(r["unrestrained_valid"] for r in detail["sweep"])


def test_mean_line_of_a_contour_with_stations_equal_but_for_rounding(tmp_path):
    # cosine stations of the upper and the lower surface that differ by 1e-16: the slope between them was noise (0.05)
    import numpy as np
    from flaap.geometry import _mean_line_file
    t = np.linspace(0, np.pi, 41)
    xu, xl = 0.5 * (1 + np.cos(t)), 0.5 * (1 - np.cos(t))
    assert np.any(np.diff(np.union1d(xu, xl)) < 1e-12)
    half = lambda x: 0.06 * np.sqrt(np.maximum(x, 0)) * (1 - x)                                       # noqa: E731
    p = tmp_path / "sec.dat"
    np.savetxt(p, np.r_[np.c_[xu, 0.16 * xu * (1 - xu) + half(xu)],
                        np.c_[xl[1:], 0.16 * xl[1:] * (1 - xl[1:]) - half(xl[1:])]], fmt="%.18g")
    xi = np.linspace(0.02, 0.98, 49)
    assert np.abs(_mean_line_file(str(p))(xi) - 0.16 * (1 - 2 * xi)).max() < 1e-6
