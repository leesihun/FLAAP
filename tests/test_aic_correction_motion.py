"""``aic_correction_motion`` / ``aic_correction_modes``: the target loading belongs to any motion, and only the picked columns
use the corrected matrix (consistency checks: a target equal to the computed loading gives factors 1)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.aero.gaf import AeroModel
from flaap.errors import InputError
from flaap.io.results_txt import parse_txt, read_result
from flaap.launcher import aero_db, run_config
from flaap.launcher.builder import build_case
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).parents[1]
PLATE = """model flutter
mode pk
structure plate
plate_root_le 0.0, 0.0, 0.0
plate_root_chord 0.5
plate_tip_le 0.3, 1.0, 0.0
plate_tip_chord 0.3
plate_nchord 4
plate_nspan 6
material aluminum
thickness 0.005
nmodes 3
nchord 4
nspan 6
bref 0.2
density 1.225
velocities 20, 200, 40
k_list 0.0001, 0.3, 0.8
plots false
"""
MACH = {"dlm": 0.5, "zona7": 1.5, "auto": 0.5}


def _case(tmp_path, text, target=None, method="dlm"):
    """The case of ``text`` with a box target written from ``target``."""
    if target is not None:
        f = tmp_path / "target.txt"
        f.write_text("kind aic_correction_target\ntable boxes\nmach box dcp_alpha\n" + "".join(
            f"{MACH[method]} {i + 1} {x!r}\n" for i, x in enumerate(np.asarray(target, float).tolist())) + "end\n")
        text += f"aic_correction pressure\naic_correction_level box\naic_correction_file {f.as_posix()}\n"
    v, rep = resolve(parse_text(PLATE + f"mach {MACH[method]}\naero_method {method}\n" + text))
    assert not [d for d in rep.diagnostics if d.severity.name == "ERROR"], [d.code for d in rep.diagnostics]
    return build_case(v, tmp_path, log=lambda *_: None)


def _out():
    return SimpleNamespace(log=lambda *_: None, summary={}, dir=None)


def _dcp(am, name):
    return np.real(np.linalg.solve(am.computed_aic(0.0), am.normalwash(0.0)))[:, am.modes.names.index(name)]


@pytest.mark.parametrize("sym", ["symmetric", "antisymmetric", "none"])
@pytest.mark.parametrize("motion", ["pitch", "2"])
def test_target_equal_to_the_computed_loading(tmp_path, sym, motion):
    """The pitch loading is the symmetric one also in an antisymmetric run."""
    ref = _case(tmp_path, f"symmetry {'symmetric' if motion == 'pitch' and sym != 'none' else sym}\n")
    am = AeroModel(ref.mesh, ref.modes, ref.mach, ref.bref)
    if motion == "pitch":
        want = np.real(np.linalg.solve(am.aic(0.0), -np.ones(ref.mesh.n)))
        want *= np.sign(want.sum())
    else:
        want = _dcp(am, str(ref.names[1]))
    case = _case(tmp_path, f"symmetry {sym}\naic_correction_motion {motion}\n", want)
    c = aero_db.dlm_aero_model(_out(), case).correction
    assert np.allclose(c.factors, 1.0, atol=1e-6)


def test_mode_target_is_reached(tmp_path):
    base = _case(tmp_path, "symmetry symmetric\n")
    am = AeroModel(base.mesh, base.modes, base.mach, base.bref)
    fac = np.linspace(0.8, 1.2, base.mesh.n)
    want = fac * _dcp(am, str(base.names[1]))
    case = _case(tmp_path, "symmetry symmetric\naic_correction_motion 2\n", want)
    got = aero_db.dlm_aero_model(_out(), case)
    p = np.real(np.linalg.solve(got.aic(0.0), got.normalwash(0.0)))[:, 1]
    assert np.allclose(p, want, rtol=1e-6)


@pytest.mark.parametrize("method", ["dlm", "zona7"])
def test_only_the_picked_columns(tmp_path, method):
    """Columns of the picked modes are those of a run with everything corrected, the others those without correction."""
    from flaap.launcher.runner import _gaf_table
    tabs = {}
    n = _case(tmp_path, "symmetry symmetric\n", method=method).mesh.n
    for key, extra in (("none", None), ("all", "aic_correction_modes all\n"), ("some", "aic_correction_modes 1, gust\n")):
        case = _case(tmp_path, "symmetry symmetric\n" + (extra or ""), None if extra is None else np.full(n, 3.0), method)
        tabs[key] = _gaf_table(_out(), case, keep_cp=False)
    q = {k: np.asarray(t.Q) for k, t in tabs.items()}
    assert not np.allclose(q["all"], q["none"], rtol=1e-3)
    assert np.allclose(q["some"][:, :, 0], q["all"][:, :, 0]) and np.allclose(q["some"][:, :, 1:], q["none"][:, :, 1:])
    assert np.allclose(tabs["some"].Qg, tabs["all"].Qg) and not np.allclose(tabs["some"].Qg, tabs["none"].Qg)


def test_groups_and_names(tmp_path):
    case = _case(tmp_path, "symmetry symmetric\n")
    pick = lambda x: aero_db.corrected_columns(SimpleNamespace(values={"aic_correction_modes": x}, names=case.names,   # noqa: E731
                                                              controls=["flap"], modal=case.modal))
    names = [str(n) for n in case.names]
    assert pick("all") is None
    e = pick("elastic")
    assert all(n in e for n in names) and "alpha" not in e and "gust" not in e and "flap" not in e
    r = pick("rigid, controls")
    assert "alpha" in r and "jig" in r and "flap" in r and names[0] not in r and "gust" not in r
    assert "alpha" in pick("alpha") and "beta" not in pick("alpha")
    two = pick(parse_text("aic_correction_modes 1, 3\n").values["aic_correction_modes"])
    assert names[0] in two and names[1] not in two and names[2] in two
    for bad in ("7", "wing"):
        with pytest.raises(InputError):
            pick(bad)


def test_run_and_report(tmp_path):
    n = _case(tmp_path, "symmetry symmetric\n").mesh.n
    f = tmp_path / "t.txt"
    f.write_text("kind aic_correction_target\namplitude 0.5\ntable boxes\nmach box dcp_alpha\n"
                 + "".join(f"0.5 {i + 1} 1.5\n" for i in range(n)) + "end\n")
    cfg = tmp_path / "c.txt"
    cfg.write_text(PLATE + f"symmetry symmetric\nmach 0.5\naic_correction pressure\naic_correction_level box\n"
                   f"aic_correction_file {f.name}\naic_correction_motion 1\naic_correction_modes elastic\n")
    run_config(str(cfg), output_dir=tmp_path / "o", verbose=False)
    s = read_result(tmp_path / "o/results.txt")["summary"]
    assert s.get("status") != "error", s.get("error")
    assert s["aic_correction"]["set1"]["motion"] and "gust" not in str(s["aic_correction"]["set1"]["corrected"])
    text = (tmp_path / "o/aic_correction.txt").read_text(encoding="utf-8")
    assert "unit generalized coordinate" in text and parse_txt(text)["tables"]


def _codes(text):
    return {d.code for d in resolve(parse_text(PLATE + "mach 0.5\nsymmetry symmetric\n" + text))[1].diagnostics
            if d.severity.name == "ERROR"}


def test_rules():
    tsd = "aic_correction pressure\naic_correction_source tsd\n"
    assert "CFG-AERODB-030" not in _codes(tsd)
    assert "CFG-AERODB-030" in _codes(tsd + "aic_correction_motion 2\n")
    assert "CFG-AERODB-030" in _codes(tsd + "aic_correction_motion 1, 2\n")
    assert "CFG-AERODB-031" not in _codes(tsd + "aic_correction_modes elastic, gust\n")
    assert "CFG-AERODB-031" in _codes(tsd + "aic_correction_modes all, 2\n")
    assert "CFG-AERODB-031" in _codes(tsd + "aic_correction_modes elastic\ntsd_increment wing\ntsd_interaction true\n")


@pytest.mark.parametrize("sym", ["symmetric", "antisymmetric"])
def test_sideslip_with_a_centreline_fin(sym):
    """The target of the fin is its physical pressure jump: the one of the full model."""
    from flaap.aero import aic_correction as AC
    from flaap.aero.gaf import rigid_aero_modes
    from flaap.geometry import Surface, build_mesh
    left = Surface("left", (0.3, -1.0, 0), 0.3, (0, 0, 0), 0.5, nchord=4, nspan=6)
    wing = Surface("wing", (0, 0, 0), 0.5, (0.3, 1.0, 0), 0.3, nchord=4, nspan=6)
    fin = Surface("fin", (0.1, 0, 0), 0.4, (0.3, 0, 0.5), 0.25, nchord=4, nspan=4)

    def model(surfaces, symmetry):
        m = build_mesh(surfaces, symmetry)
        return m, AeroModel(m, rigid_aero_modes(m, 0.0, ["plunge"]), 0.5, 0.25)

    m, am = model([left, wing, fin], "none")
    want = np.real(np.linalg.solve(am.aic(0.0), AC.motion_normalwash(m, "sideslip", 0.0, 0.25, 0.0)))[24:]
    half, am = model([wing, fin], sym)
    case = SimpleNamespace(values={"aic_correction_motion": "sideslip"}, mesh=half, bref=0.25)
    mo = aero_db._target_motion(case, am)
    got = np.real(np.linalg.solve(mo.aic(0.0), mo.wash(0.0, 0.0)))
    assert np.abs(want[24:]).min() > 0.05
    assert np.allclose(got, want, rtol=1e-3, atol=1e-3 * np.abs(want).max())


@pytest.mark.parametrize("method", ["zona6", "slender"])
def test_with_a_body(tmp_path, method):
    """Wing next to a fuselage: pitch target in an antisymmetric run, and single corrected columns."""
    from flaap.launcher.runner import _gaf_table, zona6_model
    body = ("surface1 wing, 0.0, 0.1, 0.0, 0.5, 0.3, 1.0, 0.0, 0.3, 4, 6\nbody1 fuselage, -0.6, 0.0, 0.0, 1.8, 0.1, ellipsoid, "
            f"nearest\nbody_n_axial 10\nbody_n_circ 8\nbody_method {method}\n")
    n = 24

    def run(sym, extra="", target=None):
        case = _case(tmp_path, f"symmetry {sym}\n{body}{extra}", target, "auto")
        return case, _gaf_table(_out(), case, keep_cp=False)

    _, t0 = run("antisymmetric")
    sym_case, _ = run("symmetric")
    want = np.real(zona6_model(sym_case, lambda *_: None).pitch_pressure(0.0))[:n]
    same, _ = run("antisymmetric", "", want)
    c = next(iter(same.extra["_aic_corrections"].values()))
    assert np.allclose(c.factors, 1.0, atol=1e-6)
    _, ta = run("antisymmetric", "", 0.8 * want)
    _, t1 = run("antisymmetric", "aic_correction_modes 1\n", 0.8 * want)
    assert np.allclose(t1.Q[:, :, 0], ta.Q[:, :, 0]) and np.allclose(t1.Q[:, :, 1:], t0.Q[:, :, 1:])
    assert not np.allclose(ta.Q[:, :, 1:], t0.Q[:, :, 1:], rtol=1e-3)


def test_limited_factors_come_as_close_to_the_target_as_the_limits_allow():
    """Fixing a violating factor for good can miss a target that factors inside the limits reach."""
    from scipy.optimize import lsq_linear
    from flaap.aero.aic_correction import _min_change
    rng = np.random.default_rng(3)
    worse = 0
    for _ in range(40):
        S = rng.normal(size=(6, 24))
        dC = S @ (rng.uniform(0.25, 4.5, 24) - 1.0)           # reachable with factors in [0.2, 5]
        T = rng.uniform(0.1, 3.0, 24)
        eps, lim = _min_change(S, dC, T, 0.2, 5.0)
        assert (1.0 + eps >= 0.2 - 1e-9).all() and (1.0 + eps <= 5.0 + 1e-9).all()
        worse += np.linalg.norm(S @ eps - dC) > 1e-3 * np.linalg.norm(dC)
    assert worse == 0
    # a target out of reach: nothing inside the limits is closer
    S = np.abs(S)
    dC = 10.0 * S.sum(axis=1)
    eps, lim = _min_change(S, dC, T, 0.2, 5.0)
    best = lsq_linear(S, dC, bounds=(-0.8, 4.0)).x
    assert np.linalg.norm(S @ eps - dC) <= 1.001 * np.linalg.norm(S @ best - dC)
    assert lim.any()


@pytest.mark.parametrize("name, speed, ratio, tol", [
    ("pressure", 0.356, 0.406, 0.05), ("downwash", 0.3168, 0.3827, 0.03)])
def test_agard_strip_forces_against_zaero(tmp_path, name, speed, ratio, tol):
    """ZAERO Applications Manual Vol. 1, Table 2.12: AGARD 445.6 at M 0.954 corrected to CFL3D loads."""
    run_config(str(ROOT / f"configs/flutter/ex57/config_agard_strip_forces_{name}.txt"), output_dir=str(tmp_path),
               verbose=False, overrides={"plots": False})
    s = read_result(tmp_path / "results.txt")["summary"]
    b = s["flutter_pk_boundary"]
    mu = 0.12764 * 14.5939 / (b["density"] * 4.6034 * 0.3048**3)
    assert b["V_tas"] / (0.915 * 0.3048 * 239.8 * mu**0.5) == pytest.approx(speed, rel=tol)
    assert b["f_hz"] * 2 * np.pi / 239.8 == pytest.approx(ratio, rel=tol)
    assert not s.get("warnings")


@pytest.mark.parametrize("old, new, words", [
    ("0.954  1        0.95000", "-0.954  1        0.95000", "not a Mach number"),
    ("0.954  1        0.95000", "0.954  1        0.87500", "both for")])
def test_a_target_row_is_not_left_out_or_overwritten_silently(tmp_path, old, new, words):
    text = (ROOT / "configs/flutter/ex57/strip_loads_cfl3d.txt").read_text(encoding="utf-8")
    assert text.count(old) == 1
    f = tmp_path / "t.txt"
    f.write_text(text.replace(old, new), encoding="utf-8")
    from flaap.aero.aic_correction import read_targets
    with pytest.raises(ValueError, match=words):
        read_targets(f)
