"""Flight points of the FLUTTER card of a deck (key ``aero_deck_flutter``, flaap/io/deck_flutter.py)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.errors import InputError
from flaap.io import deck_flutter as DF
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.main import preflight

CONFIGS = Path(__file__).resolve().parents[1] / "configs" / "flutter"
EX56 = CONFIGS / "ex56" / "config_swept15_deck_flutter_cards.txt"
IN, SLIN = 0.0254, 175.12683524647636                        # inch; lbf s^2/in in kg
SLUG_FT3 = 515.3788

AERO = "AERO,0,,2.0,1.0\nMKAERO1,0.5,,,,,,,\n,0.001,0.1,0.2,0.3,0.4,0.6\n"
LISTS = "FLFACT,1,0.5\nFLFACT,2,0.5\nFLFACT,3,100.,150.,200.\n"


def nastran(tmp_path, bulk, case=""):
    p = tmp_path / "wing.bdf"
    p.write_text(f"SOL 145\nCEND\n{case}BEGIN BULK\n{bulk}ENDDATA\n")
    return str(p)


ZHEAD = "AEROZ,0,YES,NO,SLIN,IN,2.0,1.0,1.0\n"
MKZ = "MKAEROZ,80,0.8,{m},,,,,,+M\n+M,0.0,0.05,0.1,0.2,0.4,0.8\n"


def zaero(tmp_path, bulk, method=0):
    p = tmp_path / "wing.inp"
    p.write_text("SOL 103\nCEND\nBEGIN BULK\n" + ZHEAD + MKZ.format(m=method) + bulk + "ENDDATA\n")
    return str(p)


def test_flfact_thru_follows_the_formula_of_the_quick_reference_guide():
    # QRG, FLFACT remark 4: FMID biases the points; the example 0.0 THRU 1.0 with 11 points and a middle of 0.5 is even
    assert np.allclose(DF.flfact(["1", "0.", "THRU", "1.", "11", ".5"]), np.linspace(0, 1, 11))
    x = np.array(DF.flfact(["1", "0.2", "THRU", "1.0", "9", "0.3"]))
    f1, fn, mid, n, i = 0.2, 1.0, 0.3, 9, np.arange(1, 10)
    want = (f1 * (fn - mid) * (n - i) + fn * (mid - f1) * (i - 1)) / ((fn - mid) * (n - i) + (mid - f1) * (i - 1))
    assert np.allclose(x, want) and np.isclose(x[4], 0.3)               # the middle point is FMID
    with pytest.raises(InputError, match="FMID"):
        DF.flfact(["1", "0.2", "THRU", "1.0", "9", "2.0"])


def test_pk_takes_density_ratio_speeds_and_reduced_frequencies(tmp_path):
    r = DF.read_deck_flutter(nastran(tmp_path, AERO + LISTS + "FLUTTER,7,PK,1,2,3,L\n"), length_scale=IN, mass_scale=SLIN)
    assert r.sid == 7 and r.keys["mach"] == 0.5
    assert np.isclose(r.keys["density"], 0.5 * 1.0 * SLIN / IN ** 3)
    lo, hi, n = r.keys["velocities"]
    assert np.isclose(lo, 100 * IN) and np.isclose(hi, 200 * IN)
    v = np.linspace(lo, hi, n)
    assert n > DF.STEPS and np.isclose(v, 150 * IN).any()               # divided, and the deck's points stay
    assert r.keys["k_list"] == [0.001, 0.1, 0.2, 0.3, 0.4, 0.6]


def test_uneven_speeds_at_one_density_are_an_even_sweep_over_the_same_range(tmp_path):
    b = AERO + "FLFACT,1,0.5\nFLFACT,2,0.5\nFLFACT,3,100.,150.,-160.,200.\nFLUTTER,7,PK,1,2,3,L\n"
    k = DF.read_deck_flutter(nastran(tmp_path, b)).keys
    assert "sweep" not in k and k["velocities"][:2] == [100.0, 200.0] and k["velocities"][2] > DF.STEPS


def test_pknl_pairs_and_the_choice_of_a_mach_number(tmp_path):
    b = AERO + ("FLFACT,1,1.0,0.8,0.6,0.5\nFLFACT,2,0.5,0.5,0.5,0.7\nFLFACT,3,100.,150.,200.,210.\n"
                "FLUTTER,7,PKNL,1,2,3,L\n")
    p = nastran(tmp_path, b)
    with pytest.raises(InputError, match="several Mach numbers") as e:
        DF.read_deck_flutter(p)
    assert "mach 0.5" in e.value.hint
    k = DF.read_deck_flutter(p, mach=0.5).keys
    q = np.array(k["sweep_pairs"]).reshape(-1, 2)
    assert k["sweep"] == "pairs" and k["pair_type"] == "density"
    for row in ((100, 1.0), (150, 0.8), (200, 0.6)):
        assert np.isclose(q, row).all(1).any()
    assert np.all(np.diff(q[:, 0]) > 0) and len(q) > DF.STEPS
    with pytest.raises(InputError, match="at least two"):
        DF.read_deck_flutter(p, mach=0.7)


def test_k_method_gives_no_speeds(tmp_path):
    b = AERO + "FLFACT,1,0.5\nFLFACT,2,0.5\nFLFACT,3,0.1,0.2,0.3,0.4,0.5,0.6\nFLUTTER,7,K,1,2,3,L\n"
    r = DF.read_deck_flutter(nastran(tmp_path, b))
    assert "velocities" not in r.keys and r.keys["k_list"] == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    assert any("no speeds" in n for n in r.notes)


@pytest.mark.parametrize("typ, value, param, want, kind", [
    ("G", 0.03, "", 0.015, "zeta"), ("CRIT", 0.02, "", 0.02, "zeta"), ("Q", 25.0, "", 0.02, "zeta"),
    ("G", 0.03, "PARAM,KDAMP,-1\n", 0.03, "g")])
def test_damping_types_of_tabdmp1(tmp_path, typ, value, param, want, kind):
    b = param + AERO + LISTS + f"FLUTTER,7,PK,1,2,3,L\nTABDMP1,5,{typ},,,,,,,\n,0.,{value},100.,{value},ENDT\n"
    k = DF.read_deck_flutter(nastran(tmp_path, b, "SDAMP = 5\nFMETHOD = 7\n")).keys
    # viscous unless PARAM KDAMP -1 makes it structural: zeta = G / 2 = CRIT = 1 / (2 Q)
    assert k["damping_type"] == kind and np.allclose(k["damping_table"], [0, want, 100, want])


def test_messages_of_a_deck_that_does_not_fit(tmp_path):
    for bulk, sid, say in ((AERO + LISTS, "auto", "no FLUTTER"),
                           (AERO + LISTS + "FLUTTER,7,PK,1,2,3,L\n", "9", "it has 7"),
                           (AERO + LISTS + "FLUTTER,7,PK,1,2,3,L\nFLUTTER,8,PK,1,2,3,L\n", "auto", "which one"),
                           (LISTS + "FLUTTER,7,PK,1,2,3,L\n", "7", "RHOREF"),
                           (AERO + LISTS + "FLUTTER,7,PK,1,2,33,L\n", "7", "33"),
                           (AERO + LISTS + "FLUTTER,7,XX,1,2,3,L\n", "7", "XX")):
        with pytest.raises(InputError, match=say):
            DF.read_deck_flutter(nastran(tmp_path, bulk), sid)


def test_zaero_fixed_density_and_pairs_with_the_units_of_the_card(tmp_path):
    fl = "FLUTTER,1,SYM,100,0,0\n"
    r = DF.read_deck_flutter(zaero(tmp_path, fl + "FIXMDEN,100,80,2.-7,SLIN,IN,1.0,0,0,+F\n+F,10000.,12000.,14000.\n"))
    assert r.keys["mach"] == 0.8 and np.isclose(r.keys["density"], 2e-7 * SLIN / IN ** 3, rtol=1e-5)
    assert np.allclose(r.keys["velocities"][:2], [254.0, 355.6]) and len(r.keys["k_list"]) == 6
    r = DF.read_deck_flutter(zaero(tmp_path, fl + "FIXMACH,100,80,,SLUG,FT,1.0,0,0,+F\n+F,500.,1.-3,900.,2.-3\n"))
    q = np.array(r.keys["sweep_pairs"]).reshape(-1, 2)
    assert np.allclose(q[[0, -1]], [[152.4, 1e-3 * SLUG_FT3], [274.32, 2e-3 * SLUG_FT3]], rtol=1e-5)


def test_zaero_matched_points_and_the_thickness_note(tmp_path):
    fl = "FLUTTER,1,SYM,100,0,0\n"
    r = DF.read_deck_flutter(zaero(tmp_path, fl + "FIXMATM,100,80,0,SLUG,FT,1.0,0,0,+F\n+F,0.,10000.,20000.\n", method=2))
    assert r.keys["sweep"] == "altitude" and np.allclose(r.keys["altitudes"][:2], [0, 6096.0])
    assert DF.THICKNESS in r.notes
    r = DF.read_deck_flutter(zaero(tmp_path, fl + "FIXHATM,100,5000.,0,SLUG,FT,1.0,0,0,+F\n+F,80\n"))
    assert np.isclose(r.keys["altitude"], 1524.0) and r.keys["mach"] == 0.8


def test_keys_of_the_config_replace_those_of_the_deck():
    r = DF.DeckFlutter(1, dict(mach=0.8, density=0.3, velocities=[100, 200, 101], k_list=[0, 1]))
    new, over = DF.merge(r, {"altitude": 3000, "mach": 0.7})
    assert "density" not in new and "mach" not in new and new["velocities"] == [100, 200, 101]
    assert sorted(over) == ["altitude", "mach"]
    pairs = DF.DeckFlutter(1, dict(sweep="pairs", pair_type="density", sweep_pairs=[1, 2, 3, 4]))
    new, over = DF.merge(pairs, {"density": 1.0})
    assert new["sweep"] == "pairs" and DF.unused(new, {"density": 1.0}) == ["density"]


def _cfg(tmp_path, *more, drop=()):
    keep = [ln for ln in EX56.read_text().splitlines() if ln.strip() and not ln.startswith("%")
            and ln.split()[0] not in ("output_dir", *drop)]
    d = EX56.parent.as_posix()
    keep = [ln.replace("../ex50", f"{d}/../ex50").replace("swept15_flutter_cards.inp", f"{d}/swept15_flutter_cards.inp")
            for ln in keep]
    p = tmp_path / "config_t.txt"
    p.write_text("\n".join([*keep, *more, f"output_dir {(tmp_path / 'out').as_posix()}"]) + "\n")
    return p


def test_a_run_from_the_deck_equals_the_run_with_the_same_keys_written_out(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(), b.mkdir()
    run_config(str(_cfg(a)), verbose=False)
    ra = read_result(str(a / "out" / "results.txt"))["summary"]
    rho = 0.236e-7 * SLIN / IN ** 3
    run_config(str(_cfg(b, "mach 1.3", f"density {rho:.10g}", "velocities 355.6, 520.7, 133", "damping_type g", "damping_table 0, 0.01, 1000, 0.01",
                        "k_list 0.02, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1", drop=("aero_deck_flutter",))), verbose=False)
    rb = read_result(str(b / "out" / "results.txt"))["summary"]
    va, vb = (r["flutter_g_boundary"]["V_tas"] for r in (ra, rb))
    assert np.isclose(va, vb, rtol=1e-5)
    # ZAERO Applications Manual Vol. 1, Listing 2.8, FLUTTER 100: 19287.64 in/s at G = 1 %
    assert abs(va / (19287.64 * IN) - 1) < 0.025
    assert ra["deck_flight_points"].startswith("FLUTTER 100 of swept15_flutter_cards.inp") and "deck_flight_points" not in rb
    text = (a / "out" / "config_resolved.txt").read_text()
    assert not any(ln.startswith("aero_deck_flutter") for ln in text.splitlines()) and "FLUTTER 100" in text
    assert not preflight(str(a / "out" / "config_resolved.txt"))[-1].has_errors()


def test_the_check_names_what_was_read_and_what_replaces_it(tmp_path):
    d = preflight(str(_cfg(tmp_path, "mach 1.2")))[-1].diagnostics
    say = [x.message for x in d if x.code == "CFG-NASTRAN-005"]
    assert any("Mach 1.3" in s and "Replaced by the config: Mach number" in s for s in say)
    d = preflight(str(_cfg(tmp_path, "aero_deck_flutter 999", drop=("aero_deck_flutter",))))[-1].diagnostics
    bad = [x for x in d if x.code == "CFG-NASTRAN-004"]
    assert bad and "100, 200" in bad[0].message and bad[0].field == "aero_deck_flutter"


def test_k_method_crossing_of_a_branch_whose_speed_turns_back(tmp_path):
    """V(k) of the flutter branch has a maximum just above the flutter speed.  Sorted by speed, the two parts of the
    branch mixed and gave false crossings 3 % below the flutter point; the K and PK methods share the point g = 0."""
    run_config(str(_cfg(tmp_path, "mode all", "damping 0", "density 0.29079", drop=("mode",))), verbose=False)
    s = read_result(str(tmp_path / "out" / "results.txt"))["summary"]
    assert np.isclose(s["flutter_k"]["velocity"], s["flutter_pk_boundary"]["V_tas"], rtol=1e-4)
    assert np.isclose(s["flutter_k"]["freq_hz"], s["flutter_pk_boundary"]["f_hz"], rtol=1e-3)
    c = s["flutter_k_crossings"]
    assert len([r for r in c if r["mode"] == 2]) == 1


@pytest.mark.parametrize("card, speed, freq", [("100", 29608.57, 149.5426), ("200", 23217.16, 148.7494)])
def test_mach_3_flutter_of_the_swept_plate_against_zaero(tmp_path, card, speed, freq):
    """ZAERO Applications Manual Vol. 1, case HA145G, output Listing 2.11: speed (in/s) and frequency at g = 1 %."""
    folder = CONFIGS / "ex56"
    text = (folder / "config_swept15_m3_deck_flutter_cards.txt").read_text(encoding="utf-8")
    text = text.replace("../ex49/ha145g.bdf", (CONFIGS / "ex49" / "ha145g.bdf").as_posix())
    text = text.replace("swept15_m3_flutter_cards.inp", (folder / "swept15_m3_flutter_cards.inp").as_posix())
    text = text.replace("aero_deck_flutter  100", f"aero_deck_flutter  {card}")
    if card == "200":
        text += "thickness_section  deck\n"
    cfg = tmp_path / "case.txt"
    cfg.write_text(text, encoding="utf-8")
    run_config(str(cfg), output_dir=str(tmp_path / "out"), verbose=False)
    got = read_result(tmp_path / "out" / "results.txt")["summary"]["flutter_g"]
    assert got["velocity"] == pytest.approx(speed * 0.0254, rel=0.025)
    assert got["freq_hz"] == pytest.approx(freq, rel=0.02)


def test_overrides_do_not_silently_keep_the_flight_points_of_another_card(tmp_path):
    with pytest.raises(ValueError, match="aero_deck_flutter"):
        run_config(str(EX56), output_dir=str(tmp_path / "out"), verbose=False, overrides={"aero_deck_flutter": "200"})
