"""Force along the flight path in the static trim: thrust - drag = nx x weight (surge in rigid_body_axes)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

EX = Path(__file__).resolve().parents[1] / "configs" / "trim" / "ex22"
LEVEL, NX = EX / "config_fsw_thrust_level.txt", EX / "config_fsw_thrust_nx.txt"
QS = 0.5 * 0.0408333333 * 306.27801**2 * 18.580608           # half model: q x 200 ft^2


def text(src, kv):
    lines = [ln for ln in src.read_text(encoding="utf-8").splitlines()
             if ln.strip() and not ln.startswith("%") and ln.split()[0] not in ("output_dir", *kv)]
    lines = [ln.replace("fsw_half.bdf", (EX / "fsw_half.bdf").as_posix()) for ln in lines]
    return "\n".join(lines + [f"{k} {x}" for k, x in kv.items() if x != ""]) + "\n"


def go(tmp_path, name, src=LEVEL, ok=True, **kv):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(text(src, kv), encoding="utf-8")
    r = run_config(cfg, output_dir=tmp_path / name, verbose=False)
    if not ok:
        return r
    assert r["status"] == "ok", r["error"]
    return r["summary"]


def codes(src=LEVEL, **kv):
    _, rep = resolve(parse_text(text(src, kv)))
    return {d.code for d in rep.diagnostics if d.code.startswith("CFG-TRIM") and d.severity.name != "NOTICE"}


def test_given_thrust_and_drag_set_the_acceleration(tmp_path):
    """The case of the ZAERO manual (thrust 0.0625 q S, drag 0.01 q S): nx = (T - D) / W; the lift balance does not
    change, and the pitching moment only by nx acting on the mass centre 9 mm above the thrust line."""
    s = go(tmp_path, "nx", NX)
    assert s["drag_N"] == pytest.approx(0.01 * QS, rel=1e-6)
    assert s["nx"] == pytest.approx((2224.1 - 0.01 * QS) / s["weight_N"], rel=1e-8)
    assert s["CD_trim"] == pytest.approx(0.01) and s["drag_basis"] == "half model"
    old = go(tmp_path, "linked", EX / "config_fsw_flap_linked.txt")
    assert s["alpha_deg"] == pytest.approx(old["alpha_deg"], rel=2e-4)
    assert "nx" not in old and "drag_N" not in old


def test_nx_and_free_thrust(tmp_path):
    """A prescribed nx and the thrust as the unknown is the same state the other way round."""
    a = go(tmp_path, "a", NX)
    b = go(tmp_path, "b", NX, nx=a["nx"], trim_free="alpha, ELEV, thrust")
    assert b["applied_forces"]["thrust"] == pytest.approx(-2224.1, rel=1e-6)
    assert b["nx"] == pytest.approx(a["nx"], rel=1e-9)


def test_drag_derivatives(tmp_path):
    s = go(tmp_path, "d", trim_drag="", applied_force1="name=thrust node=90 dir=-1,0,0 amp=1",
           aero_derivative2="variable=alpha, drag=0.002, per=deg", aero_derivative3="variable=ELEV, drag=0.1")
    cd = 0.01 + 0.002 * s["alpha_deg"] + 0.1 * np.radians(s["elev_deg"])
    assert s["CD_trim"] == pytest.approx(cd, rel=1e-6)
    assert s["applied_forces"]["thrust"] == pytest.approx(cd * QS, rel=1e-6)


def test_induced_drag_and_inclined_thrust(tmp_path):
    """Thrust x cos = drag, and the thrust carries its part of the weight."""
    s = go(tmp_path, "i")
    T = s["applied_forces"]["thrust"]
    assert s["CD_trim"] == pytest.approx(0.01 + s["CDi_trim"], rel=1e-9)
    assert T * 0.99939 == pytest.approx(s["drag_N"], rel=1e-5)
    lift = s["CL_trim"] * QS
    assert lift + T * 0.034899 == pytest.approx(s["weight_N"], rel=1e-4)
    assert s["lift_to_drag"] == pytest.approx(lift / s["drag_N"], rel=1e-6)


def test_pressure_drag_of_a_flat_rigid_wing(tmp_path):
    """Without leading-edge suction the force of flat rigid panels is normal to them: D = L alpha."""
    s = go(tmp_path, "p", fe_factors="E:1, 1e6", trim_drag="pressure", aero_derivative1="", rigid_body_axes="plunge, surge",
           trim_free="alpha, thrust", trim_fixed="pitch_rate, 0, ELEV, 0, AILERON, 0", applied_force1="name=thrust node=90 dir=-1,0,0 amp=1")
    assert s["CD_trim"] == pytest.approx(s["CL_trim"] * np.radians(s["alpha_deg"]), rel=1e-6)
    assert s["applied_forces"]["thrust"] == pytest.approx(s["drag_N"], rel=1e-9)


def test_survey_cases_with_nx(tmp_path):
    """A flight case may have its own nx."""
    s = go(tmp_path, "s", mode="survey", survey_source="cases", nx="", nz="", velocity="",
           flight_case1="name=level velocity=306.27801 nz=1 density=0.0408333333 mach=0.9",
           flight_case2="name=faster velocity=306.27801 nz=1 density=0.0408333333 mach=0.9 nx=0.1")
    from flaap.io.results_txt import read_result
    a, b = (read_result(next((tmp_path / "s" / "cases").glob(f"*{n}*")) / "results.txt")["summary"] for n in ("level", "faster"))
    dT = b["applied_forces"]["thrust"] - a["applied_forces"]["thrust"]
    assert b["nx"] == pytest.approx(0.1) and a["nx"] == 0.0
    assert dT * 0.99939 == pytest.approx(0.1 * a["weight_N"] + b["drag_N"] - a["drag_N"], rel=1e-5)
    assert s


def test_preflight():
    assert not codes() and not codes(NX)
    assert "CFG-TRIM-016" in codes(rigid_body_axes="plunge, pitch", nx="", trim_free="alpha, ELEV")     # drag not used
    assert "CFG-TRIM-016" in codes(trim_drag="", aero_derivative1="")                                  # no drag at all
    assert "CFG-TRIM-015" in codes(mach=1.2)
    _, rep = resolve(parse_text(text(LEVEL, {"rigid_body_axes": "plunge, pitch"})))
    assert any("surge" in f"{d.message} {d.hint}" for d in rep.diagnostics if d.field in ("nx", "rigid_body_axes"))


def test_structure_held_along_x(tmp_path):
    r = go(tmp_path, "held", ok=False, spc_set=2)
    assert r["status"] == "error" and "release x" in r["error"]


def test_zaero_deck_drag_and_nx(tmp_path):
    from flaap.io.nastran_aero import trim_equivalents
    from test_zaero_deck import _c7, _read
    none = [""] * 6
    var = [("TRIMVAR", 1, "ALPHA", *none, 0.002, "NONE", "NONE", "NONE", "NONE", "NONE"),
           ("TRIMVAR", 7, "THKCAM", *none, 0.01, "NONE", 0.02, "NONE", "NONE", "NONE"),
           ("TRIMVAR", 8, "THRUST", *none, 0.0625, *[0.0] * 5)]

    def trim(nx, thrust=-1.0):
        d = _read(tmp_path, _c7(), ("MKAEROZ", 10, 0.3), *var,
                  ("TRIM", 100, 10, 1000.0, *[""] * 7, 50.0, *[""] * 5, "TRUE", nx, "NONE", 1.0, "NONE", "NONE", "NONE", "",
                   1, "FREE", 7, 1.0, 8, thrust), aeroz=(0, "NO", "NO", "KG", "M", 0.3, 2.0, 0.3))
        return [trim_equivalents(d, velocity=100.0, path=p)[0] for p in (False, True)]

    old, new = trim("FREE")
    assert "nx" not in old["keys"].get("trim_free", "") and old["derivatives"] == ["variable=zero, lift=0.02"]
    assert any("DCD" in n and "surge" in n for n in old["notes"])
    assert "nx" in new["keys"]["trim_free"] and not new["unmapped"]
    assert new["derivatives"] == ["variable=alpha, drag=0.002, per=deg", "variable=zero, lift=0.02, drag=-0.0525"]
    old, new = trim(-0.2)
    assert any("NX" in x for x in old["unmapped"]) and "nx" not in old["keys"]
    g = 1.0 if new["keys"]["nz"] == 1.0 else 1 / 9.80665
    assert new["keys"]["nx"] == pytest.approx(0.2 * g)                    # ZAERO's x is aft, FLAAP's nx forward
    _, new = trim(0.0, "FREE")
    assert new["keys"]["nx"] == 0.0 and any("applied_forceN" in x for x in new["unmapped"])


def test_nastran_urdd1(tmp_path):
    """URDD1 along the x of the deck's reference frame (here aft): nx = -URDD1; free: nx in trim_free."""
    from flaap.io.nastran_aero import read_aero_deck, trim_equivalents
    from test_nastran_aero_deck_fixes import _controls, _plate, _write
    d = read_aero_deck(str(_write(tmp_path, "u.bdf", _plate(aero=_controls(
        [(4, "ail_l", "ail_r", -1.0)], [(4, 0.3, 1000.0, "URDD3", 1.0, "URDD1", 0.5)])))))
    (old,), (new,) = (trim_equivalents(d, path=p) for p in (False, True))
    assert any("URDD1" in x for x in old["unmapped"]) and "nx" not in old["keys"]
    assert not any("URDD1" in x for x in new["unmapped"])
    assert new["keys"]["nx"] == pytest.approx(-0.5 * new["keys"]["nz"])
    d = read_aero_deck(str(_write(tmp_path, "f.bdf", _plate(aero=_controls(
        [(4, "ail_l", "ail_r", -1.0)], [(4, 0.3, 1000.0, "URDD3", 1.0)])))))
    (old,), (new,) = (trim_equivalents(d, path=p) for p in (False, True))
    assert "nx" not in old["keys"]["trim_free"] and "nx" in new["keys"]["trim_free"].split(", ")
