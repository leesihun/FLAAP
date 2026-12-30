"""Station loads of models whose mass comes from a deck or a re-oriented FE model: net (air load + inertia), as for the
built-in FE models."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap import launcher
from flaap.atmosphere import isa
from flaap.io.results_txt import read_result
from flaap.launcher.survey_routes import _row_cases, critical_cases
from flaap.launcher.trim_ext_spec import case_spec
from flaap.loads_net import _equation_size
from flaap.vn_diagram import RHO0

ROOT = Path(__file__).resolve().parents[1]
FREE = """structure plate
symmetry none
clamp none
rigid_body_axes plunge, roll
plate_root_le 0.0, -1.5, 0.0
plate_root_chord 0.30
plate_tip_le 0.0, 1.50, 0.0
plate_tip_chord 0.30
plate_nchord 4
plate_nspan 40
thickness 0.004
nmodes 14
surface1 wing, 0.0, -1.5, 0.0, 0.30, 0.0, 1.5, 0.0, 0.30, 6, 32
mach 0.0
altitude 0.0
velocity 25
damping 0.02
station1 cut, 0.15, 0.4125, 0.0, 0.0, 1.0, 0.0
"""


def go(cfg, out, **over):
    launcher.run_config(str(cfg), output_dir=str(out), verbose=False, **over)
    res = read_result(str(out / "results.txt"))
    assert res["status"] == "ok", res.get("error")
    return res["summary"]


def test_gust_on_a_free_wing(tmp_path):
    """The station load of a free wing in a gust is the moment that its elements carry, not the air load, which is about
    ten times larger; the critical output is a net load."""
    row = range(101, 105)                                                     # centres at y = 0.4125 m
    text = ("model gust\nmode discrete\ngust_shape 1-cos\ngust_velocity 5\ngust_gradients 1.5, 1.5, 1\ngust_refine 0\n"
            "element_stress true\nstress_outputs " + ", ".join(f"element{e}.My" for e in row) + "\n")
    cfg, out = tmp_path / "c.txt", tmp_path / "out"
    cfg.write_text(FREE + text, encoding="utf-8")
    s = go(cfg, out)
    h = read_result(str(out / "timehist_gust.txt"))["series"]
    el = read_result(str(out / "timehist_element_stress.txt"))["series"]
    a = 0.075 * sum(np.asarray(x, float) for k, x in el.items() if k.lower().endswith(".my"))
    net, air = (np.asarray(h[f"cut.Mx.{p}"], float) for p in ("fsm", "aero"))
    assert np.abs(a - net).max() < 0.02 * np.abs(net).max()
    assert np.abs(air).max() > 5 * np.abs(net).max()
    assert s["critical_output"].endswith(".fsm")


def test_static_trim_of_a_deck(tmp_path):
    """The loads of the summary are the net loads of loads_trim.txt, and thrust against drag leaves a finite residual."""
    src = ROOT / "configs/trim/ex22/config_fsw_thrust_level.txt"
    deck = (src.parent / "fsw_half.bdf").as_posix()
    keep = [ln for ln in src.read_text(encoding="utf-8").splitlines() if ln.split()[:1] != ["loads_output"]]
    cfg = tmp_path / "c.txt"
    cfg.write_text("\n".join(keep).replace("fsw_half.bdf", deck) + "\nloads_output true\n", encoding="utf-8")
    s = go(cfg, tmp_path / "out")
    d = read_result(str(tmp_path / "out" / "loads_trim.txt"))
    part = {r["part"]: r for r in d["stations"] if r["station"] == "root" and r["method"] == "fsm"}
    assert part["inertia"]["Fz"] < -1000.0
    assert part["net"]["Mx"] == pytest.approx(part["aero"]["Mx"] + part["inertia"]["Mx"], rel=1e-6)
    assert s["loads"]["root.Mx"] == pytest.approx(part["net"]["Mx"], rel=1e-3)
    assert d["equilibrium_residual"] < 1e-6
    assert "surge" in d["equilibrium_note"]


SURVEY = """model trim
symmetry symmetric
spc_set 2
rigid_body_axes plunge, pitch
trim_free alpha, ELEV
trim_fixed pitch_rate, 0, AILERON, 0
structure nastran
structure_file {deck}
units ft_slug_s
aero_deck {deck}
rigid_modes true
mach 0.9
density 1.225
velocity 306.27801
station1 root, 9.144, 0, 0, 0, 1, 0, caero1100
plots false
"""


def test_survey_of_a_deck(tmp_path):
    """The span loads of a load survey on a deck are net loads and say so; its largest load is the one of the same
    flight case trimmed alone."""
    base = SURVEY.format(deck=(ROOT / "configs/trim/ex22/fsw_half.bdf").as_posix())
    one, many = tmp_path / "one.txt", tmp_path / "many.txt"
    one.write_text(base + "mode static\nnz 2.5\n", encoding="utf-8")
    many.write_text(base + "mode survey\nflight_case1 name=pull velocity=306.27801 nz=2.5\n"
                    "flight_case2 name=level velocity=306.27801 nz=1\n", encoding="utf-8")
    alone = go(one, tmp_path / "one")
    go(many, tmp_path / "many")
    env = {r["load"]: r for r in read_result(str(tmp_path / "many" / "survey_loads.txt"))["envelope"]}
    for c in ("root.Fz", "root.Mx", "root.My"):
        assert env[c]["max_case"] == "pull"
        assert env[c]["max"] == pytest.approx(alone["loads"][c], rel=1e-5)
    assert read_result(str(tmp_path / "many" / "spanload_survey.txt"))["method"] == "fsm"


def test_speed_of_a_flight_case():
    """A flight case gives its speed as true airspeed, equivalent airspeed or Mach number with an altitude."""
    v = {"flight_case1": "name=a mach=0.5 altitude=5000", "flight_case2": "name=b eas=100 altitude=5000",
         "flight_case3": "name=c mach=0.5", "flight_case4": "name=d velocity=150 mach=0.5", "altitude": 1000.0}
    a, b, c, d = _row_cases(v)
    air = isa(5000.0)
    assert a["velocity"] == pytest.approx(0.5 * air.speed_of_sound)
    assert a["mach"] == 0.5 and a["density"] == pytest.approx(air.density)
    assert 0.5 * b["density"] * b["velocity"] ** 2 == pytest.approx(0.5 * RHO0 * 100.0 ** 2)
    assert c["velocity"] == pytest.approx(0.5 * isa(1000.0).speed_of_sound)
    assert d["velocity"] == 150.0
    for row, words in (("nz=1", "speed is missing"), ("mach=0.5", "only with an altitude"), ("eas=0", "positive"),
                       ("mach=0.5 density=1", "only with an altitude"), ("velocity=9 eas=9", "not both")):
        with pytest.raises(ValueError, match=words):
            case_spec(row, "flight_case1")


def test_a_load_that_is_always_zero_has_no_critical_case():
    env = [{"load": "root.Mx", "max": 5.0, "max_case": "a", "min": 1.0, "min_case": "b"},
           {"load": "rudder.hinge", "max": 0.0, "max_case": "a", "min": 0.0, "min_case": "a"}]
    assert critical_cases(env) == {"a": ["max root.Mx"], "b": ["min root.Mx"]}


def test_size_of_a_rigid_equation():
    """The largest part counts; an equation without load is measured by the size of the contributions that cancel."""
    nm = SimpleNamespace(rigid=[0, 1], Phi=np.array([[1.0, 1.0], [1.0, -1.0], [1.0, 0.0]]))
    air, inertia = np.array([2.0, 2.0, 0.0]), np.array([0.0, 0.0, -4.0])
    assert _equation_size(nm, air, inertia, None) == pytest.approx([4.0, 4e-9])
    assert _equation_size(nm, 0 * air, inertia, None) == pytest.approx([4.0, 0.0], abs=1e-20)


DECK = """model transient
mode force
structure nastran
structure_file {deck}
units si
nmodes {n}
damping 0.02
symmetry symmetric
surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 6, 10
mach 0.0
density 1.225
velocity 20.0
load1 name=jet at=0.25,0.75,0 dof=fz shape=half_sine amp=20 t0=0.05 dur=0.05
t_end 0.2
dt 0.002
"""


def test_static_completeness_of_a_deck(tmp_path):
    """The share of the static deflection that the modes hold is also given for a deck; it grows with the modes."""
    share = []
    for n in (2, 12):
        cfg = tmp_path / f"c{n}.txt"
        cfg.write_text(DECK.format(n=n, deck=(ROOT / "configs/flutter/ex36/wing_tiptank.bdf").as_posix()), encoding="utf-8")
        share.append(go(cfg, tmp_path / f"o{n}")["static_completeness"]["jet"])
    assert 0.0 < share[0] < share[1] <= 1.0 + 1e-6


def test_completeness_by_both_models():
    """The solution of the nodal mass model equals that of the FE model itself."""
    from flaap.launcher.builder import build_case
    from flaap.launcher.parser import parse_text
    from flaap.launcher.specs import resolve
    from flaap.loads_net import nodal_mass_model
    from flaap.transient import static_share
    text = ("model flutter\nmode pk\nstructure plate\nsymmetry symmetric\nplate_root_chord 0.5\nplate_tip_le 0.35, 1.0, 0.0\n"
            "plate_tip_chord 0.3\nthickness 0.003\nnmodes 4\nsurface1 wing, 0.0, 0.0, 0.0, 0.50, 0.35, 1.00, 0.0, 0.30, 4, 6\n"
            "mach 0.0\naltitude 0.0\nvelocities 10, 20, 3\n")
    case = build_case(resolve(parse_text(text))[0], ROOT)
    p = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])
    rows = [[(len(case.modal.nodes) - 1, p)], [(len(case.modal.nodes) // 2, p)]]
    Fg = np.stack([case.modal.shapes[r[0][0], :].T @ p if case.modal.shapes.ndim == 3 and case.modal.shapes.shape[1] == 6
                   else p @ case.modal.shapes[:, r[0][0]].T for r in rows], axis=1)
    a = static_share(case.modal.fe, 0, case.K, rows, Fg)
    b = static_share(None, 0, case.K, rows, Fg, nodal_mass_model(case)[0])
    assert a == pytest.approx(b, rel=1e-6)
    assert all(0.1 < x <= 1.0 for x in a)
