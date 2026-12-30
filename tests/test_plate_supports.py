"""structure plate, key plate_supports: free / clamped / simply supported edges (flaap/structures/plate.py)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.main import preflight
from flaap.structures.plate import parse_edge_supports

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "validation" / "113_flutter_panel_piston_tnd3171" / "input"
# HA145HA panel of case 113 in SI (ha145ha_panel.bdf: 10 in square, T 0.041 in, MAT1 E 1.03e7 psi, G 3.9e6 psi,
# RHO 0.1, PARAM WTMASS 0.0025907; 1 lbf = 4.4482216152605 N, 1 in = 0.0254 m)
PANEL = """model modal
structure plate
plate_root_le 0.0, 0.0, 0.0
plate_tip_le 0.0, 0.254, 0.0
plate_root_chord 0.254
plate_tip_chord 0.254
plate_nchord {n}
plate_nspan {n}
thickness 0.0010414
young 71016000119.634
poisson 0.32051282051282
material_density 2768.65393382
nmodes {m}
plots false
"""


def _freqs(tmp_path, text, name):
    p = tmp_path / f"config_{name}.txt"
    p.write_text(text)
    run_config(str(p), output_dir=str(tmp_path / name), verbose=False)
    return np.array(read_result(tmp_path / name / "modes.txt")["freq_hz"])


def test_parse_edge_supports():
    assert parse_edge_supports("all simple") == dict.fromkeys(("root", "tip", "le", "te"), "simple")
    assert parse_edge_supports(["root clamped", "te simple"]) == {"root": "clamped", "tip": "free", "le": "free",
                                                                  "te": "simple"}
    assert parse_edge_supports(["all", "simple", "root", "clamped"])["root"] == "clamped"
    for bad in ("root", "root hinged", "nose clamped"):
        with pytest.raises(ValueError):
            parse_edge_supports(bad)


def test_simply_supported_panel_matches_the_case_113_deck(tmp_path):
    """Same modes as the Nastran bulk deck of case 113 (SPC 3 on the edges, read by structure nastran): the deck's PSHELL
    has no MID3 (no transverse shear), the MITC4 plate has it, so the plate is lower by a few 1e-4, growing with the
    mode number; with MID3 added to the deck they agree within 3e-4."""
    plate = _freqs(tmp_path, PANEL.format(n=10, m=15) + "plate_supports all simple\n", "plate")
    deck = _freqs(tmp_path, f"model modal\nstructure nastran\nstructure_file {CASE / 'ha145ha_panel.bdf'}\n"
                            "units in_lbf_s\nnmodes 15\nplots false\n", "deck")
    np.testing.assert_allclose(plate, deck, rtol=1.2e-3)
    assert np.all(plate < deck)
    assert plate[0] == pytest.approx(deck[0], rel=2e-4)
    # MSC Nastran real eigenvalue of the same 10 x 10 deck: 78.575 Hz (guide PDF p.561, validation/113 README)
    assert plate[0] == pytest.approx(78.575, rel=8e-3)
    np.testing.assert_allclose(plate[1], plate[2], rtol=1e-8)                 # (1,2) / (2,1) pair of a square plate


def test_root_clamped_edge_equals_the_clamp_key(tmp_path):
    base = PANEL.format(n=4, m=4)
    a = _freqs(tmp_path, base + "clamp y, 0.0\n", "clamp")
    b = _freqs(tmp_path, base + "plate_supports root clamped\n", "edges")
    np.testing.assert_allclose(a, b, rtol=1e-10)


def test_simply_supported_plate_converges_to_kirchhoff(tmp_path):
    """f11 = (pi / 2) (2 / a^2) sqrt(D / rho t) of the simply supported square plate."""
    E, nu, t, rho, a = 71016000119.634, 0.32051282051282, 0.0010414, 2768.65393382, 0.254
    D = E * t ** 3 / (12 * (1 - nu ** 2))
    f11 = np.pi / 2 * 2 / a ** 2 * np.sqrt(D / (rho * t))
    assert f11 == pytest.approx(78.28, abs=0.02)                               # guide PDF p.545-546: 78.28
    f = _freqs(tmp_path, PANEL.format(n=16, m=1) + "plate_supports all simple\n", "fine")
    assert f[0] == pytest.approx(f11, rel=5e-3)


def test_plate_supports_diagnostics(tmp_path):
    p = tmp_path / "config_a.txt"
    p.write_text(PANEL.format(n=4, m=4) + "plate_supports all hinged\n")
    assert ("CFG-CLAMP-005", "plate_supports") in {(d.code, d.field) for d in preflight(p)[-1].diagnostics}
    p.write_text(PANEL.format(n=4, m=4) + "plate_supports all simple\nclamp_spring 100\n")
    assert ("CFG-CLAMP-006", "clamp_spring") in {(d.code, d.field) for d in preflight(p)[-1].diagnostics}
    p.write_text(PANEL.format(n=4, m=4) + "plate_supports all simple\n")
    assert not [d for d in preflight(p)[-1].diagnostics if d.severity.name == "ERROR"]
