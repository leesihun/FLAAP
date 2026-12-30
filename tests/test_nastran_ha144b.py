"""MSC Nastran HA144B (static aileron roll) and HA146B (transient roll), BAH wing with the GENEL flexibility.

Decks: validation/30_maneuver_simple_ha146b/input/ha144b.bdf and ha146b.bdf (transcription of Listings 7-8 / 9-4 of
the MSC Nastran Aeroelastic Analysis User's Guide).  Reference numbers are copied from the guide's Listing 7-9
(validation/30_maneuver_simple_ha146b/input/reference_msc_nastran_ha144b.txt)."""
import os
import tempfile

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN = os.path.join(ROOT, "validation", "30_maneuver_simple_ha146b", "input")
DECK = os.path.join(IN, "ha144b.bdf")
needs_deck = pytest.mark.skipif(not os.path.exists(DECK), reason="HA144B deck not present")


@needs_deck
def test_spline_overlap_rule_picks_aileron_spline():
    """SPLINE2 102 (grids 1..11, boxes 2001..2016) overlaps SPLINE1 104 (3 grids, boxes 2005..2018): the six aileron
    boxes follow the dedicated control-surface spline, the other overlapped boxes the wing spline."""
    from flaap.io.nastran_aero import _spline_owner, read_aero_deck
    deck = read_aero_deck(DECK)
    n_box = max(int(b) for sp in deck.splines for b in np.asarray(sp["boxes"], int)) + 1
    log = []
    owner = _spline_owner(deck, n_box, log.append)
    assert owner is not None and log
    by_eid = {sp["eid"]: i for i, sp in enumerate(deck.splines)}
    ctrl = {int(b) for lst in deck.controls.values() for boxes, _ in lst for b in np.asarray(boxes, int)}
    both = [b for b in range(n_box)
            if sum(b in set(np.asarray(sp["boxes"], int)) for sp in deck.splines) > 1]
    assert both
    for b in both:
        want = by_eid[104] if b in ctrl else by_eid[102]
        assert owner[b] == want


@needs_deck
def test_trim_roll_matches_listing_7_9():
    """Unit aileron rotation, q 4.0075 psi: pb/2V of the free-rolling trim and the unrestrained Cl_aile."""
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    with tempfile.TemporaryDirectory() as td:
        run_config(os.path.join(IN, "config_ha144b_trim.txt"), output_dir=td, verbose=False, overrides={"plots": False})
        s = read_result(os.path.join(td, "results.txt"))["summary"]
    assert abs(abs(float(s["pb_2V"])) / 0.2032838 - 1.0) < 2e-4            # Nastran ROLL 'pb/2V' (Listing 7-9)


@needs_deck
def test_maneuver_accepts_aero_deck_key():
    """model maneuver reads aero_deck and does not ask for a control surface key of its own (CFG-REQ-002)."""
    from flaap.launcher import parse_config, resolve
    pc = parse_config(os.path.join(IN, "config_ha146b_roll.txt"))
    vals, rep = resolve(pc)
    assert not rep.has_errors(), [d.message for d in rep.diagnostics if d.severity.name == "ERROR"]
    assert vals["aero_deck"].endswith("ha146b.bdf")


@needs_deck
def test_maneuver_roll_fits_genel_model_and_reports_bank_angle():
    """rigid_body_axes roll on a GENEL structure (wing grids carry only T3): the fit uses the DOFs the modes move;
    the output has the bank angle and roll rate series."""
    from flaap.io.results_txt import read_result
    from flaap.launcher import run_config
    with tempfile.TemporaryDirectory() as td:
        run_config(os.path.join(IN, "config_ha146b_roll.txt"), output_dir=td, verbose=False,
                   overrides={"plots": False, "t_end": 0.6, "dt": 0.005})
        r = read_result(os.path.join(td, "timehist_maneuver.txt"))
    S = r["series"]
    assert "phi [deg]" in S and "p [deg/s]" in S
    phi = np.asarray(S["phi [deg]"])
    assert np.all(np.isfinite(phi))
    assert abs(phi[-1]) > 0.0                                               # the aileron pulse rolls the aircraft
