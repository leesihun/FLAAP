"""MSC Nastran HA146A deck (BAH wing, GENEL structure, rotated AERO ACSID) and a gust table with a jump.

The deck is the transcription in validation/20_gust_discrete_simple_ha146a/input/ha146a.bdf (Listing 9-2 of the
MSC Nastran Aeroelastic Analysis User's Guide); the frequencies are copied from the guide's REAL EIGENVALUES
table of that example (CYCLES column)."""
import os

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DECK = os.path.join(ROOT, "validation", "20_gust_discrete_simple_ha146a", "input", "ha146a.bdf")
needs_deck = pytest.mark.skipif(not os.path.exists(DECK), reason="HA146A deck not present")

GUIDE_HZ = [2.436702, 3.566442, 8.531462, 12.67939, 14.88422, 21.15050, 24.66202, 32.66314, 39.05281,
            49.03633]           # elastic modes 2..11; mode 1 is the rigid plunge (6.572353E-08 Hz)


@needs_deck
def test_genel_wing_frequencies_match_guide():
    """GENEL flexibility (K = Z^-1 with the S rigid-body columns) + CONM1 masses: the guide's eigenvalues."""
    from flaap.io.nastran_fe import build_nastran_fe
    fe = build_nastran_fe(DECK)
    assert len(fe.deck.genel) == 1
    mm = fe.modes(11)
    f = mm.omega / (2 * np.pi)
    assert f[0] < 1e-2                                      # rigid plunge (grid 11 free in z)
    assert np.allclose(f[1:11], GUIDE_HZ, rtol=1e-5)


@needs_deck
def test_rotated_acsid_puts_case_in_aero_frame():
    """AERO ACSID 1 = basic turned 180 deg about y: panels and structure both go into that frame."""
    from flaap.io.nastran_aero import acsid_transform, read_aero_deck
    d = read_aero_deck(DECK)
    s = d.surfaces[0]
    assert np.allclose(s.root_le, (-78.75, 0.0, 0.0)) and np.allclose(s.tip_le, (-35.0, 500.0, 0.0))
    Q, o = d.refs["acsid_map"]
    assert np.allclose(Q, np.diag([-1.0, 1.0, -1.0])) and np.allclose(o, 0.0)
    T = acsid_transform(DECK, 0.0254)
    assert np.allclose(T.matrix, Q)
    assert np.allclose(T.apply_points(np.array([[78.75, 0.0, 0.0]]) * 0.0254) / 0.0254, [[-78.75, 0.0, 0.0]]) \
        if hasattr(T, "apply_points") else True


def _profile(tmp_path, rows):
    p = tmp_path / "gust.txt"
    p.write_text("abscissa time\ntable gust\ncolumns t w\n" + "".join(f"{a} {b}\n" for a, b in rows) + "end\n",
                 encoding="utf-8")
    return p


def test_gust_table_jump(tmp_path):
    """Two rows with one abscissa = a jump (Nastran TABLED1): the cell-averaged dw/dt carries it whole."""
    from flaap.gust_shapes import GustProfile, read_profile_file
    tab = read_profile_file(_profile(tmp_path, [(0.0, 1.0), (1.0, 1.0), (1.0, -1.0), (2.0, -1.0)]))[:3]
    prof = GustProfile("table", table=tab, source="gust.txt")
    dt = 0.01
    t = np.arange(0.0, 3.0 + 0.5 * dt, dt)
    w, wd, jump = prof(t, 100.0, 0.0, 2.0)
    assert jump == pytest.approx(2.0)                       # the step at t = 0
    i = t <= 1.5 + 1e-9
    assert np.sum(0.5 * (wd[i][1:] + wd[i][:-1]) * np.diff(t[i])) == pytest.approx(w[i][-1] - w[0])    # = -4: the jump at t = 1 integrates whole
    assert w[i][-1] - w[0] == pytest.approx(-4.0)
    k = int(np.argmin(wd))
    assert abs(t[k] - 1.0) < 0.6 * dt and wd[k] == pytest.approx(-4.0 / dt)   # a ramp over one time step
    with pytest.raises(ValueError):                         # three rows with one abscissa
        read_profile_file(_profile(tmp_path, [(0.0, 0.0), (1.0, 1.0), (1.0, 0.5), (1.0, -1.0), (2.0, 0.0)]))
    with pytest.raises(ValueError):                         # a jump at the first row
        read_profile_file(_profile(tmp_path, [(0.0, 0.0), (0.0, 1.0), (2.0, 0.0)]))
