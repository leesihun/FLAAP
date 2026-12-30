"""aero_method strip (flaap.aero.strip.strip_mesh_table): Theodorsen strip theory from a config - surfaceN box rows or the
CAERO4 / PAERO4 strips of an aero_deck - for flutter and trim divergence.  Reference: MSC Nastran example HA145C
(Aeroelastic Analysis User's Guide 2023.1, PDF p.459-460): K-method flutter 1152 ft/s at 3.0189 Hz, divergence
1419.8 ft/s; the deck is configs/flutter/ex43/ha145c.bdf."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModes
from flaap.aero.strip import JONES, circulation, strip_gaf_table, strip_mesh_table, theodorsen
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config

ROOT = Path(__file__).resolve().parents[1]
DECK = ROOT / "configs" / "flutter" / "ex43" / "ha145c.bdf"
FT = 0.3048


def test_jones_circulation():
    k = np.array([0.05, 0.1, 0.3, 1.0])
    cj, ce = circulation(k, "jones"), theodorsen(k)
    assert circulation(0.0, "jones") == 1.0 and np.all(cj.imag < 0)
    assert np.max(np.abs(cj - ce)) < 0.02                           # W. P. Jones: within ~1 % of Theodorsen
    assert np.allclose(circulation(k, (0.0,) + JONES[1:]), circulation(k, "jones") - 1.0)   # b0 = 0 shifts by 1


def test_mesh_strips_equal_the_beam_formula_for_rigid_chords():
    """Heave + pitch modes on a rectangular wing: the box-row strips give the GAFs of strip_gaf_table (axis at 40 %)."""
    sf = Surface("w", (0.0, 0.0, 0.0), 2.0, (0.0, 6.0, 0.0), 2.0, nchord=4, nspan=6)
    mesh = build_mesh([sf])
    xea = 0.8
    xc = mesh.colloc[:, 0]
    hc = np.stack([np.ones(mesh.n), -(xc - xea)], axis=1)          # heave up, pitch nose up about x = 0.8
    hx = np.stack([np.zeros(mesh.n), -np.ones(mesh.n)], axis=1)
    modes = AeroModes(hc, hx, hc.copy(), ["heave", "pitch"])
    kk = np.array([0.0, 0.1, 0.5])
    t = strip_mesh_table(mesh, modes, 0.0, 1.0, kk, gust=False)
    ref = strip_gaf_table(np.array([0.0, 6.0]), np.array([[1.0, 0], [1.0, 0]]), np.array([[0, 1.0], [0, 1.0]]),
                          2.0, 0.4, kk, bref=1.0, nstrip=6)
    assert np.allclose(t.Q, ref.Q, rtol=1e-10, atol=1e-10)


def _cfg(tmp_path, text, name):
    p = tmp_path / f"{name}.txt"
    p.write_text(text + f"output_dir {tmp_path / name}\nplots false\n", encoding="utf-8")
    run_config(p, verbose=False)
    return read_result(tmp_path / name / "results.txt")


BASE = (f"structure nastran\nstructure_file {DECK}\nunits in_lbf_s\naero_deck {DECK}\naero_method strip\n"
        "nmodes 10\nmach 0.0\ndensity 1.22557\n")


def test_ha145c_strip_k_flutter_and_divergence_from_the_caero4_deck(tmp_path):
    r = _cfg(tmp_path, "model flutter\nmode k\n" + BASE + "k_list 0.0001, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.20, "
             "0.50, 1.0, 1.5\n", "k")
    s = r["summary"]
    assert s["strip_count"] == 6
    assert abs(s["flutter_k"]["velocity"] / FT / 1152.0 - 1) < 0.005          # MSC 1152 ft/s
    assert abs(s["flutter_k"]["freq_hz"] / 3.0189 - 1) < 0.005
    assert abs(s["V_divergence"] / FT / 1419.8 - 1) < 0.002                   # MSC 1419.8 ft/s
    d = _cfg(tmp_path, "model trim\nmode divergence\n" + BASE, "div")["summary"]
    assert abs(d["V_divergence"] / FT / 1419.8 - 1) < 0.002


def test_paero4_circulation_approximation_is_read(tmp_path):
    """PAERO4 CIRC 2 + AEFACT (M, b0, b1, beta1, b2, beta2) = W. P. Jones (HA145D without its aileron): PK flutter
    1143.1 ft/s (validation 116 script); on CAERO4 strips the PAERO4 circulation wins over strip_theodorsen."""
    t = DECK.read_text(encoding="utf-8").replace(
        "PAERO4  4001    0       0       0       0       0.0     0.0     0.0     +PA41",
        "PAERO4  4001    0       0       2       2       0.0     0.0     0.0     +PA41").replace(
        "\nENDDATA", "\nAEFACT  2       0.0     1.0     -0.165  0.041   -0.335  0.320\nENDDATA")
    deck = tmp_path / "ha145c_jones.bdf"
    deck.write_text(t, encoding="utf-8")
    pk = "model flutter\nmode pk\nvelocities 300, 400, 101\nk_list 0.0, 0.001, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 1.5\n"
    a = _cfg(tmp_path, pk + BASE.replace(str(DECK), str(deck)), "deck_jones")["summary"]["flutter_pk"]["velocity"]
    rb = _cfg(tmp_path, pk + BASE + "strip_theodorsen jones\n", "key_jones")["summary"]
    assert abs(a / FT / 1143.1 - 1) < 0.005
    assert rb["flutter_pk"]["velocity"] > 1.005 * a and "strip_theodorsen jones is not used" in str(rb["warnings"])
    # the summary says what the strips really used, not the key default "exact"
    sa = _cfg(tmp_path, pk + BASE.replace(str(DECK), str(deck)), "deck_jones_sum")["summary"]["strip_theodorsen"]
    assert "CAERO4 4000" in sa and "CIRC 2" in sa and "AEFACT 2" in sa and "exact" not in sa
    assert "CIRC 0" in _cfg(tmp_path, pk + BASE, "deck_exact_sum")["summary"]["strip_theodorsen"]


def test_strip_key_summary_without_deck(tmp_path):
    """No aero_deck: the summary names the strip_theodorsen value that was used."""
    r = _cfg(tmp_path, "model trim\nmode divergence\nstructure goland\naero_method strip\nstrip_theodorsen jones\n",
             "nodeck")
    assert r["summary"]["strip_theodorsen"] == "jones"


def test_caero4_strips_are_named_caero4_in_the_spline_coverage_warning(tmp_path):
    """HA145C: SPLINE2 100 covers strips 4001 - 4005 of the six CAERO4 4000 strips; the log and the warning must say
    CAERO4 4000, not CAERO1."""
    import warnings
    from flaap.launcher.builder import build_case
    lines = []
    vals, rep = resolve(parse_text(f"model flutter\nmode pk\n" + BASE + "velocities 300, 400, 5\nk_list 0.0, 0.1, 0.5\n"
                                   "plots false\n"))
    assert not rep.has_errors(), [x.message for x in rep.diagnostics]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        build_case(vals, tmp_path, log=lines.append)
    txt = "\n".join(lines) + "\n".join(str(x.message) for x in w)
    assert "SPLINE2 100 on CAERO4 4000" in txt
    assert "boxes (on CAERO4 4000)" in txt and "CAERO1 4000" not in txt


def test_strip_only_where_its_gafs_suffice_and_caero4_needs_it():
    diag = lambda text: [(d.code, d.field) for d in resolve(parse_text(text))[1].diagnostics]  # noqa: E731
    for mode in ("static", "divergence", "loads", "control", "derivatives"):
        assert ("CFG-STRIP-001", "aero_method") not in diag(f"model trim\nmode {mode}\nstructure goland\n"
                                                            "aero_method strip\nvelocity 100\n")
    assert ("CFG-KEY-003", "strip_theodorsen") in diag("model flutter\nmode pk\nstructure goland\naero_method dlm\n"
                                                       "strip_theodorsen jones\n")
    from flaap.io.nastran_aero import AeroDeckError, prepare_deck
    with pytest.raises(AeroDeckError, match="aero_method strip"):
        prepare_deck({"structure": "nastran", "aero_method": "dlm"}, DECK, log=lambda *a: None)
