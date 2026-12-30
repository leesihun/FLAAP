"""ZAERO ASE and GLOADS cards of the aero deck (keys ``aero_deck_ase``, ``aero_deck_gloads``; flaap/io/deck_ase.py).

The decks are small ones written here (the clamped plate of test_zaero_deck with a trailing-edge flap).  Each run
with the deck is compared with the same case written as FLAAP keys (consistency checks, not a validation)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.errors import InputError
from flaap.io import deck_ase as DA
from flaap.io import deck_flutter as DF
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from test_zaero_deck import SPLINE, _c7, _structure, _write, _z

HINGE = [("CORD2R", 9, 0, 0.15, 0.0, 0.0, 0.15, 0.0, 1.0, 1.15, 0.0, 0.0), ("PANLST2", 61, 1000, 1005, 1007),
         ("AESURFZ", "FLAP", "SYM", 9, 61, "", 10), ("ACTU", 10, 1.0e6, 3.0e4, 200.0)]
SPEEDS = [5.0 * i for i in range(1, 13)]                     # 5 .. 60 m/s, even: velocities 5, 60, DF._count(12)
MK = ("MKAEROZ", 80, 0.0, 0, "", "", "", "", "", 0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0)
FLUTTER = [MK, ("FLUTTER", 100, "SYM", 100, 4, 0, 0), ("FIXMDEN", 100, 80, 1.225, "KG", "M", 1.0, 0, 0, *SPEEDS)]
LAW = [("ASE", 1, 2, 100, "", 10), ("MINSTAT", 10, 1), ("ASECONT", 2, 3, 4, 5, 6, 7),
       ("SURFSET", 3, "FLAP"), ("SENSET", 4, 30), ("ASESNSR", 30, 1, 142, 3, 1.0),
       ("TFSET", 5, 41, 42), ("SISOTF", 41, 1, 0, 200.0, 200.0), ("CJUNCT", 42, 1, 1, -0.5),
       ("GAINSET", 6, 51), ("ASEGAIN", 51, 30, 1, 41, 1, 61, "DEN"),
       ("TABLED1", 61, "LINEAR", "LINEAR", "NO", "NO", 1.0, "", "", 1.0, 1.0, 1.5, 2.0, "ENDT"),
       ("CNCTSET", 7, 71, 72), ("CONCT", 71, 41, 1, 42, 1), ("CONCT", 72, 42, 1, 10, 1)]
# the same control system written as keys: ACTU A0 / (s^3 + A2 s^2 + A1 s + A0); SISOTF 200 / (s + 200); the density
# table of ASEGAIN 51 as a schedule; the CJUNCT gain; the CONCT into the actuator of FLAP
KEYS_LAW = """actuator1 flap, tf, num=1000000, den=1, 200, 30000, 1000000
sensor1 s30, rate, node=142, dir=0, 0, 1, gain=1
element1 g51, gain, k=1, in=s30, out=g51
schedule1 g51, rho, 1, 1, 1.5, 2
element2 tf41, tf, num=200, den=1, 200, in=g51, out=tf41
element3 cj42, gain, k=-0.5, in=tf41, out=cj42
element4 to_flap, gain, k=1, in=cj42, out=flap_cmd
"""
K_LIST = "k_list 0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0\n"


def _deck(tmp_path, *cards, name="wing.inp", law=LAW, flutter=FLUTTER):
    return _write(tmp_path, name, _z(_c7(), *SPLINE, *HINGE, *flutter, *law, *cards))


def _config(tmp_path, deck, body, name):
    s = _structure(tmp_path)
    text = (f"structure nastran\nstructure_file {s.as_posix()}\naero_deck {deck.as_posix()}\nplots false\n"
            f"animation false\n{body}output_dir {(tmp_path / ('out_' + name)).as_posix()}\n")
    return _write(tmp_path, f"config_{name}.txt", text)


# ------------------------------------------------------------------------------------------------ cards -> keys
def test_control_system_cards_become_the_rows_of_the_control_law(tmp_path):
    r = DA.read_deck_ase(str(_deck(tmp_path)), "auto")
    want = parse_text(KEYS_LAW).values
    for k in want:
        assert r.keys[k] == want[k], k
    assert not [k for k in r.keys if DA.LAW.match(k) and k not in want]
    assert r.keys["mach"] == 0.0 and r.keys["density"] == 1.225 and r.keys["nmodes"] == 4
    assert r.keys["velocities"] == [5.0, 60.0, DF._count(12)]
    assert r.keys["symmetry"] == "symmetric" and r.keys["k_list"] == [0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0]
    assert any("RAAID 10" in n for n in r.notes)


def test_units_of_the_flight_condition_card(tmp_path):
    """Inches and slinch: the sensor reads deck inches (gain 1 / 0.0254 per metre), the density table is slinch/in^3,
    a rotational component (SC 5) is an angular velocity with no length unit."""
    fl = [MK, ("FLUTTER", 100, "SYM", 100, 4, 0, 0),
          ("FIXMDEN", 100, 80, "1.1468-7", "SLIN", "IN", 1.0, 0, 0, *[s / 0.0254 for s in SPEEDS])]
    law = [c if c[0] != "ASESNSR" else ("ASESNSR", 30, 1, 142, 3, 2.0) for c in LAW] + [("SENSET", 4, 30, 31),
                                                                                         ("ASESNSR", 31, 1, 142, 5)]
    law = [c for c in law if c != ("SENSET", 4, 30)]
    r = DA.read_deck_ase(str(_deck(tmp_path, law=law, flutter=fl)), 1)
    s1, s2 = r.keys["sensor1"], r.keys["sensor2"]
    want = parse_text(f"sensor1 s30, rate, node=142, dir=0, 0, 1, gain={2.0 / 0.0254:.10g}\n"
                      "sensor2 s31, rot_rate, node=142, axis=0, 1, 0, gain=1\n").values
    assert s1 == want["sensor1"] and s2 == want["sensor2"]
    slin = DF._MASS["SLIN"] / 0.0254 ** 3
    sched = r.keys["schedule1"]
    assert np.isclose(float(sched[2]), 1.0 * slin) and np.isclose(float(sched[4]), 1.5 * slin)
    assert np.isclose(r.keys["density"], 1.1468e-7 * slin)


def _swap(cards, old, new):
    return [new if c[:2] == old[:2] else c for c in cards]


@pytest.mark.parametrize("hinge, law, match", [
    (HINGE, _swap(LAW, ("ASESNSR", 30), ("ASESNS1", 30, "GRIDGT3", 142)), "ASESNS1"),
    (HINGE, _swap(LAW, ("SISOTF", 41), ("MIMOSS", 41, 2, 1, 1, "KS")), "MIMOSS"),
    (HINGE, _swap(LAW, ("ASEGAIN", 51), ("ASEGAIN", 51, 30, 1, 41, 1, 61, "VEL")), "VEL"),
    (HINGE, _swap(LAW, ("CNCTSET", 7), ("CNCTSET", 7, 71, 72, 73)) + [("CONCT", 73, 41, 1, 10, 1)], "both feed"),
    (_swap(HINGE, ("AESURFZ", "FLAP"), ("AESURFZ", "FLAP", "SYM", 9, 61)), LAW, "no actuator"),
])
def test_what_the_sources_do_not_state_is_an_error(tmp_path, hinge, law, match):
    deck = _write(tmp_path, "w.inp", _z(_c7(), *SPLINE, *hinge, *FLUTTER, *law))
    with pytest.raises(InputError, match=match):
        DA.read_deck_ase(str(deck), 1)


def test_pairs_of_speed_and_density_are_refused(tmp_path):
    fl = [MK, ("FLUTTER", 100, "SYM", 100, 4, 0, 0),
          ("FIXMACH", 100, 80, "", "KG", "M", 1.0, 0, 0, 30.0, 1.0, 30.0, 1.2)]
    with pytest.raises(InputError, match="one density"):
        DA.read_deck_ase(str(_deck(tmp_path, flutter=fl)), 1)


def test_a_row_of_the_config_replaces_the_whole_control_system(tmp_path):
    deck = _deck(tmp_path)
    cfg = _config(tmp_path, deck, "model ase\nmode flutter_suppression\naero_deck_ase 1\n"
                  "sensor1 tip, rate, node=142, dir=0, 0, 1\nelement1 k, gain, k=0.1, in=tip, out=flap_cmd\n"
                  "actuator1 flap, 2, 20, 0.7\n", "own")
    vals, rep = resolve(parse_text(Path(cfg).read_text(encoding="utf-8"), Path(cfg)))
    assert not rep.has_errors(), [d.message for d in rep.diagnostics]
    assert vals["element1"] == parse_text("element1 k, gain, k=0.1, in=tip, out=flap_cmd\n").values["element1"]
    assert "element2" not in vals and "schedule1" not in vals
    assert vals["mach"] == 0.0 and vals["density"] == 1.225                     # the flight points stay the deck's
    assert "CFG-NASTRAN-005" in {d.code for d in rep.diagnostics}


# ------------------------------------------------------------------------------------------------ complete runs
def _closed_loop(tmp_path, body, name):
    out = tmp_path / f"out_{name}"
    run_config(str(_config(tmp_path, _deck(tmp_path, name=f"{name}.inp"), body, name)), verbose=False)
    r = read_result(out / "results.txt")
    assert r["status"] == "ok", r.get("error")
    closed = read_result(out / "flutter_closed.txt")
    g_open = np.asarray(read_result(out / "flutter_open.txt")["g"], float)
    assert np.abs(np.asarray(closed["g"], float) - g_open).max() > 1e-3          # the control law acts
    return r["summary"], closed


def test_ase_deck_reproduces_the_keys(tmp_path):
    head = "model ase\nmode flutter_suppression\n"
    s_deck, t_deck = _closed_loop(tmp_path, head + "aero_deck_ase auto\n", "deck")
    s_keys, t_keys = _closed_loop(tmp_path, head + "mach 0.0\ndensity 1.225\nnmodes 4\nsymmetry symmetric\n"
                                  f"velocities 5, 60, {DF._count(12)}\n" + K_LIST + KEYS_LAW, "keys")
    for k in ("V_f_open", "V_f_closed", "control_law", "actuators", "sensors"):
        assert s_deck[k] == s_keys[k], k
    for k in ("V", "freq", "g"):                                  # closed-loop V-g / V-f of every branch
        np.testing.assert_allclose(np.asarray(t_deck[k], float), np.asarray(t_keys[k], float), rtol=1e-9, atol=1e-12)


GLOADS = [MK, ("FLUTTER", 200, "SYM", 201, 4, 0, 0), ("FIXMDEN", 201, 80, 1.225, "KG", "M", 1.0, 0, 0, 30.0),
          ("CGUST", 300, "DRY", 50.0, 0.033333, "", "", "", 1.0), ("GLOADS", 400, "", 200, "", "", 300)]


def test_gloads_cgust_cards(tmp_path):
    deck = _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *GLOADS))
    r = DA.read_deck_gloads(str(deck))
    assert r.keys["velocity"] == 30.0 and r.keys["density"] == 1.225 and r.keys["mach"] == 0.0
    assert r.keys["gust_psd"] == "dryden" and r.keys["turbulence_length"] == 50.0
    assert r.keys["turbulence_intensity"] == 1.0 and r.keys["turbulence_method"] == "direct"
    for card, match in ((("CGUST", 300, "VK2", 50.0, 0.033333, "", "", "", 1.0), "VK2"),
                        (("DGUST", 300, "OMCOS", 0.2, 0.05, -10.0), "DGUST"),
                        (("GLOADS", 400, 5, 200, "", "", 300), "control system")):
        cards = [c for c in GLOADS if c[0] != card[0]] + [card]
        if card[0] == "DGUST":
            cards = [c for c in GLOADS if c[0] != "CGUST"] + [card]
        with pytest.raises(InputError, match=match):
            DA.read_deck_gloads(str(_write(tmp_path, "g2.inp", _z(_c7(), *SPLINE, *cards))))


def test_gloads_deck_reproduces_the_keys(tmp_path):
    deck = _write(tmp_path, "g.inp", _z(_c7(), *SPLINE, *GLOADS))
    res = {}
    for name, body in (("deck", "aero_deck_gloads 400\n"),
                       ("keys", "velocity 30\ndensity 1.225\nmach 0.0\nnmodes 4\nsymmetry symmetric\n" + K_LIST
                        + "gust_psd dryden\nturbulence_length 50\nturbulence_intensity 1.0\nturbulence_method direct\n")):
        out = tmp_path / f"out_{name}"
        run_config(str(_config(tmp_path, deck, "model gust\nmode continuous\n" + body, name)), verbose=False)
        r = read_result(out / "results.txt")
        assert r["status"] == "ok", r.get("error")
        res[name] = r["summary"]
    num = {k: v for k, v in res["keys"].items() if isinstance(v, (int, float)) and not isinstance(v, bool)}
    assert num
    for k, v in num.items():
        assert res["deck"][k] == pytest.approx(v, rel=1e-10, abs=1e-14), k
