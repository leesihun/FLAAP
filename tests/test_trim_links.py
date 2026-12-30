"""trim_links: controls that follow another trim variable, and the ZAERO TRIMLNK card that gives them."""
import math

import pytest

from flaap.io.nastran_aero import trim_equivalents
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve
from test_trim_ext import DEMO, run
from test_zaero_deck import LATERAL, _c7, _read

TAIL = dict(trim_free="alpha, tail", applied_force1="name=tail at=6.5,0,0 dof=fz")


def test_link_to_alpha_equals_prescribed_and_scheduled(tmp_path):
    a = run(tmp_path, "a", **TAIL, trim_links="elevator, alpha, -0.8")
    assert a["controls_deg"]["elevator"] == pytest.approx(-0.8 * a["alpha_deg"], rel=1e-6)
    assert a["trim_links"] == {"elevator": "-0.8 x alpha"}
    b = run(tmp_path, "b", **TAIL, deflections=f"elevator, {a['controls_deg']['elevator']!r}")
    s = run(tmp_path, "s", **TAIL, control_schedule1="elevator, alpha, -40, 32, 40, -32")
    for o in (b, s):
        assert o["alpha_deg"] == pytest.approx(a["alpha_deg"], rel=1e-5)
        assert o["applied_forces"]["tail"] == pytest.approx(a["applied_forces"]["tail"], rel=1e-4)


def test_link_to_a_rate_and_sum(tmp_path):
    """Units of the ratio: deg per deg/s; two rows for one control add up."""
    a = run(tmp_path, "a", **TAIL, trim_fixed="pitch_rate, 6", trim_links="elevator, pitch_rate, 0.25, elevator, alpha, 0.1")
    assert a["controls_deg"]["elevator"] == pytest.approx(1.5 + 0.1 * a["alpha_deg"], rel=1e-6)


def test_limits_of_the_follower_bound_the_variable(tmp_path):
    """Redundant trim (alpha, elevator, tail) where the tail force follows the elevator is determined again; with the
    limits of the follower it is refused when they leave no solution."""
    kw = dict(trim_free="alpha, elevator", applied_force1="name=tail at=6.5,0,0 dof=fz")
    a = run(tmp_path, "a", **kw, trim_links="tail, elevator, 50")
    e = a["controls_deg"]["elevator"]
    assert a["applied_forces"]["tail"] == pytest.approx(50.0 * e, rel=1e-6)
    lim = 25.0 * abs(e)
    with pytest.raises(AssertionError):
        run(tmp_path, "b", **kw, trim_links="tail, elevator, 50", control_limits=f"tail, {-lim!r}, {lim!r}")


@pytest.mark.parametrize("text", ["elevator, alpha", "elevator, alpha, x", "alpha, elevator, 1", "elevator, elevator, 1",
                                  "elevator, alpha, 1, tail, elevator, 1"])
def test_malformed_links_are_refused(text):
    rep = resolve(parse_text("\n".join(f"{k} {str(x).lower()}" for k, x in DEMO.items()) + "\ntrim_free tail\n"
                             "applied_force1 name=tail at=6.5,0,0 dof=fz\ntrim_links " + text + "\n"))[1]
    assert rep.has_errors() and any(d.field == "trim_links" for d in rep.diagnostics)


def test_free_or_held_follower_is_refused():
    for extra in ("trim_free alpha, elevator", "trim_free alpha\ndeflections elevator, 2",
                  "trim_free alpha\ncontrol_schedule1 elevator, mach, 0, 0, 1, 1"):
        rep = resolve(parse_text("\n".join(f"{k} {str(x).lower()}" for k, x in DEMO.items())
                                 + f"\n{extra}\ntrim_links elevator, alpha, 0.5\n"))[1]
        assert any(d.code == "CFG-TRIM-014" for d in rep.diagnostics), extra


def _deck(tmp_path, links, trimvars, on_trim, half="YES"):
    """ZAERO deck with ELEV (SYM) and AIL (ANTISYM); ``trimvars`` = {id: (label, TRIMLNK id)}."""
    cards = [c for c in LATERAL if c[0] != "TRIMVAR"]
    return _read(tmp_path, _c7(), *cards, ("AESURFZ", "ELEV", "SYM", 9, 61), ("AESURFZ", "AIL", "ANTISYM", 9, 62), *links,
                 *(("TRIMVAR", i, lab, "", "", il) for i, (lab, il) in trimvars.items()),
                 ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "G", "NONE", "NONE", 1.0, "NONE", 0.0, "NONE", "",
                  *on_trim), aeroz=(0, half, "NO", "KG", "M", 0.3, 2.0, 0.3))


def test_shipped_flap_link_against_zaero(tmp_path):
    """ZAERO 9.2 Applications Manual Vol. 1, Table 4.7 (p. 4-36), flexible: ALPHA 13.8 deg, CANARD 17.78 deg.

    The canard is a small difference of large moments (flap derivatives of the two codes differ by 9 %), hence its band."""
    from pathlib import Path
    from flaap.launcher import run_config
    cfg = Path(__file__).parents[1] / "configs/trim/ex22/config_fsw_flap_linked.txt"
    r = run_config(cfg, output_dir=tmp_path / "o", verbose=False)
    assert r["status"] == "ok", r["error"]
    s = r["summary"]
    assert s["alpha_deg"] == pytest.approx(13.8, rel=0.03)
    assert s["controls_deg"]["elev"] == pytest.approx(17.78, abs=2.6)
    assert s["controls_deg"]["aileron"] == pytest.approx(s["alpha_deg"], rel=1e-9)


def test_trimlnk_card(tmp_path):
    """TRIMVAR ALPHA refers to TRIMLNK 10, whose dependent variable is ELEV (Applications Manual, forward swept wing)."""
    d = _deck(tmp_path, [("TRIMLNK", 10, "SYM", 0.5, 1000)], {1: ("ALPHA", 10), 1000: ("ELEV", "")}, (1, "FREE"))
    t, = trim_equivalents(d)
    assert t["links"] == ["elev", "alpha", 0.5] and not t["unmapped"] and t["keys"]["trim_free"] == "alpha"
    # the dependent control of the other half is not solved here
    d = _deck(tmp_path, [("TRIMLNK", 10, "SYM", 0.5, 1000)], {1: ("ALPHA", 10), 1000: ("AIL", "")}, (1, "FREE"))
    t, = trim_equivalents(d)
    assert not t["links"] and any("AIL = 0.5 x ALPHA" in x for x in t["away"])
    # a control [deg] that follows PRATE [p b / 2V, right wing up]; b = 2 m, V = 100 m/s.  roll_rate is right wing down
    d = _deck(tmp_path, [("TRIMLNK", 10, "ANTI", 2.0, 1000)], {1: ("PRATE", 10), 1000: ("AIL", "")}, (1, "FREE"), "NO")
    t, = trim_equivalents(d, velocity=100.0)
    assert t["links"][:2] == ["ail", "roll_rate"] and not t["unmapped"]
    assert t["links"][2] == pytest.approx(-2.0 * math.radians(1.0) * 2.0 / 200.0)
    # the same rate prescribed on the card: PRATE 0.1 gives 0.2 deg of aileron
    d = _deck(tmp_path, [("TRIMLNK", 10, "ANTI", 2.0, 1000)], {1: ("PRATE", 10), 1000: ("AIL", "")}, (1, 0.1), "NO")
    t, = trim_equivalents(d, velocity=100.0)
    rate = float(t["keys"]["trim_fixed"].split("roll_rate ")[1].split(",")[0])
    assert rate * t["links"][2] == pytest.approx(0.2, rel=1e-6)
    # LOWER / UPPER of a rate, in p b / 2V too: more free variables than the one equation (NZ), full model
    d.trims[100].update(vars={"ALPHA": None, "QRATE": None, "PRATE": None}, links={}, acc={"nz": 1.0},
                        limits={"QRATE": (-0.01, 0.02), "PRATE": (-0.1, 0.3)})
    lim = trim_equivalents(d, velocity=100.0)[0]["limits"]
    assert lim[0] == "pitch_rate" and lim[1:3] == pytest.approx([math.degrees(x * 200.0 / 0.3) for x in (-0.01, 0.02)])
    assert lim[3] == "roll_rate" and lim[4:] == pytest.approx([math.degrees(x * 200.0 / 2.0) for x in (-0.3, 0.1)])
    d = _deck(tmp_path, [("TRIMLNK", 10, "ANTI", 2.0, 1000)], {1: ("PRATE", 10), 1000: ("AIL", "")}, (1, 0.1), "NO")
    # without the speed the ratio is not known: it stops
    assert any("trim_links" in u for u in trim_equivalents(d)[0]["unmapped"])
    # on the TRIM card and linked at the same time
    d = _deck(tmp_path, [("TRIMLNK", 10, "SYM", 0.5, 2)], {1: ("ALPHA", 10), 2: ("ELEV", "")}, (1, "FREE", 2, 1.0))
    assert any("on the TRIM card too" in u for u in trim_equivalents(d)[0]["unmapped"])
    with pytest.raises(Exception, match="TRIMLNK 11 not found"):
        _deck(tmp_path, [], {1: ("ALPHA", 11)}, (1, "FREE"))
