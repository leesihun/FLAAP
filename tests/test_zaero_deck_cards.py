"""Preflight words of the deck cards a case reads (aero_deck_ase, aero_deck_gloads, aero_deck_trim): what Studio and
the run say about them.  Small decks written here (the plate of test_zaero_deck); consistency checks, not a
validation."""
from pathlib import Path

import pytest

from flaap.io import deck_ase as DA
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from test_zaero_deck import SPLINE, _c7, _structure, _write, _z
from test_zaero_deck_ase import FLUTTER, GLOADS, HINGE, LAW, _config, _deck


def _check(tmp_path, deck, body, name="c"):
    cfg = _config(tmp_path, deck, body, name)
    return resolve(parse_text(Path(cfg).read_text(encoding="utf-8"), Path(cfg)))


def _codes(rep, sev=None):
    return {d.code for d in rep.diagnostics if sev is None or d.severity.name == sev}


def test_card_ids_of_a_deck(tmp_path):
    ids = DA.card_ids(_deck(tmp_path, *GLOADS))
    assert ids == {"zaero": True, "ASE": [1], "GLOADS": [400], "CGUST": [300]}


def test_a_law_row_that_drops_deck_rows_is_a_warning(tmp_path):
    """One row of the config replaces the deck's whole control system (the rule stays): said by CFG-NASTRAN-008,
    with the deck rows that are lost; the record of the card keeps the deck's rows as config text for Studio."""
    vals, rep = _check(tmp_path, _deck(tmp_path), "model ase\nmode flutter_suppression\naero_deck_ase 1\n"
                       "sensor1 tip, rate, node=142, dir=0, 0, 1\n")
    w = [d for d in rep.diagnostics if d.code == "CFG-NASTRAN-008"]
    assert len(w) == 1 and w[0].severity.name == "WARNING" and w[0].field == "sensor1"
    assert "actuators included" in w[0].message and "Actuator 1" in w[0].message
    rec = vals["_aero_deck_ase"]
    assert rec["law_dropped"] is True and rec["card"] == "ASE 1" and rec["file"] == "wing.inp"
    assert rec["deck_keys"]["actuator1"] == "flap, tf, num=1000000, den=1, 200, 30000, 1000000"
    assert "actuator1" not in vals                                   # the deck's actuator is not used


def test_all_deck_rows_copied_into_the_case_is_no_warning(tmp_path):
    deck = _deck(tmp_path)
    rec = _check(tmp_path, deck, "model ase\nmode flutter_suppression\naero_deck_ase 1\n", "a")[0]["_aero_deck_ase"]
    assert rec["law_dropped"] is False
    rows = "".join(f"{k} {v}\n" for k, v in rec["deck_keys"].items() if DA.LAW.match(k))
    vals, rep = _check(tmp_path, deck, "model ase\nmode flutter_suppression\naero_deck_ase 1\n" + rows, "b")
    assert "CFG-NASTRAN-008" not in _codes(rep) and not rep.has_errors()
    assert vals["_aero_deck_ase"]["law_dropped"] is True
    assert vals["actuator1"] == parse_text(f"actuator1 {rec['deck_keys']['actuator1']}\n").values["actuator1"]


def test_card_id_words(tmp_path):
    rep = _check(tmp_path, _deck(tmp_path), "model ase\nmode flutter_suppression\naero_deck_ase yes\n")[1]
    msg = next(d.message for d in rep.diagnostics if d.code == "CFG-NASTRAN-004")
    assert "the number of an ASE card" in msg


def test_unreadable_gloads_card_is_the_cause_of_the_missing_velocity(tmp_path):
    cards = [c for c in GLOADS if c[0] != "CGUST"] + [("CGUST", 300, "VK2", 50.0, 0.033333, "", "", "", 1.0)]
    rep = _check(tmp_path, _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *cards)),
                 "model gust\nmode continuous\naero_deck_gloads auto\n")[1]
    req = next(d for d in rep.diagnostics if d.code == "CFG-REQ-001" and d.field == "velocity")
    assert req.caused_by == "CFG-NASTRAN-004"
    assert [d.code for d in rep.roots() if d.severity.name == "ERROR"] == ["CFG-NASTRAN-004"]


def test_gloads_card_id_is_read_in_mode_continuous_only(tmp_path):
    deck = _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *GLOADS))
    vals, rep = _check(tmp_path, deck, "model gust\nmode discrete\naero_deck_gloads auto\nvelocity 30\n")
    assert "CFG-KEY-003" in _codes(rep, "WARNING") and "CFG-NASTRAN-004" not in _codes(rep)
    assert "_aero_deck_gloads" not in vals


def test_deck_spectrum_of_a_zaero_deck_points_to_the_gloads_card(tmp_path):
    deck = _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *GLOADS))
    rep = _check(tmp_path, deck, "model gust\nmode continuous\ngust_psd deck\nvelocity 30\n")[1]
    d = next(d for d in rep.diagnostics if d.code == "CFG-GUST-031")
    assert "GLOADS card id" in d.message and "GLOADS 400" in d.message and d.hint.startswith("aero_deck_gloads auto")


TRIM = [("MKAEROZ", 10, 0.5), ("CORD2R", 9, 0, 0.15, 0.0, 0.0, 0.15, 0.0, 1.0, 1.0, 0.0, 0.0),
        ("PANLST2", 61, 1000, 1001, 1003), ("AESURFZ", "ELEV", "SYM", 9, 61),
        ("TRIMVAR", 1, "ALPHA"), ("TRIMVAR", 2, "ELEV"), ("TRIMVAR", 3, "QRATE"),
        ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "G", "NONE", "NONE", 1.0,
         "NONE", 0.0, "NONE", "", 1, "FREE", 2, "FREE", 3, 0.0)]


@pytest.mark.parametrize("body, code, words", [
    ("aero_deck_trim 7\nvelocity 40.406\n", "CFG-TRIM-017", "has no TRIM card 7; its TRIM cards are 100"),
    ("aero_deck_trim 100\nvelocity 40.406\nmach 0.5\n", None, None),                  # q 1000 Pa at 1.225 kg/m^3
    ("aero_deck_trim 100\nvelocity 30\nmach 0.5\n", "CFG-TRIM-018", "q 1000 Pa (the case's velocity and density give 551.25 Pa)"),
    ("aero_deck_trim 100\nvelocity 40.406\n", "CFG-TRIM-018", "is for Mach 0.5 (the case has 0)"),
])
def test_trim_card_is_checked_before_the_run(tmp_path, body, code, words):
    deck = _write(tmp_path, "t.inp", _z(_c7(), *SPLINE, *TRIM))
    rep = _check(tmp_path, deck, "model trim\nmode static\n" + body)[1]
    found = [d for d in rep.diagnostics if d.code in ("CFG-TRIM-017", "CFG-TRIM-018")]
    if code is None:
        assert not found
        return
    assert [d.code for d in found] == [code] and words in found[0].message
    if code == "CFG-TRIM-018":
        assert found[0].severity.name == "WARNING" and found[0].hint.splitlines()[0] in ("mach 0.5", "velocity 40.4061   # q 1000 Pa at the case's density")


def test_trim_card_id_is_checked_in_mode_derivatives(tmp_path):
    deck = _write(tmp_path, "t.inp", _z(_c7(), *SPLINE, *TRIM))
    rep = _check(tmp_path, deck, "model trim\nmode derivatives\naero_deck_trim 3\nvelocity 40\n")[1]
    assert "CFG-TRIM-017" in _codes(rep, "ERROR") and "CFG-TRIM-018" not in _codes(rep)


def test_gust_result_names_the_card(tmp_path):
    deck = _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *GLOADS))
    out = tmp_path / "out_run"
    run_config(str(_config(tmp_path, deck, "model gust\nmode continuous\naero_deck_gloads 400\n", "run")), verbose=False)
    s = read_result(out / "results.txt")["summary"]
    assert s["deck_card"] == "GLOADS 400 of g.inp" and s["deck_card_text"].startswith("GLOADS 400 of g.inp: Mach 0")


def test_trim_card_of_another_flight_condition_is_a_run_warning(tmp_path):
    """trim_routes._deck_trim: the card's Mach number and q differ from the case's -> FlaapWarning (results.txt
    warnings), and the summary names the card."""
    import types
    import warnings
    from flaap.io.nastran_aero import read_aero_deck
    from flaap.launcher.trim_routes import _deck_trim
    from flaap.notices import FlaapWarning
    d = read_aero_deck(str(_write(tmp_path, "t.inp", _z(_c7(), *SPLINE, *TRIM))))
    out = types.SimpleNamespace(summary={}, log=lambda *a, **k: None)
    with warnings.catch_warnings(record=True) as got:
        warnings.simplefilter("always")
        _deck_trim(out, {"aero_deck_trim": 100}, types.SimpleNamespace(extra={"aero_deck": d}, mach=0.0), V=30.0,
                   rho=1.225)
    msgs = [str(w.message) for w in got if issubclass(w.category, FlaapWarning)]
    assert any("q = 1000 Pa" in m and "551.25 Pa" in m for m in msgs) and any("Mach 0.5" in m for m in msgs)
    assert out.summary["trim_card"] == "TRIM 100 of t.inp"
