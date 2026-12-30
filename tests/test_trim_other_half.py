"""trim_other_half (right and left side from a symmetric and an antisymmetric half-model trim), spc_set and the
centreline fin of a symmetric half model.

Reference numbers: MSC Nastran Aeroelastic Analysis User's Guide 2023.1 (validation/gui_2026-12-10/sources/
msc_aeroelastic_2023_1.pdf), example HA144E, trim results of subcase 2 on PDF page 335."""
from pathlib import Path

import numpy as np
import pytest

from flaap.errors import InputError
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from flaap.launcher.trim_halves import side_rows

EX = Path(__file__).resolve().parents[1] / "configs/trim/ex22"
SYM, ANTI = EX / "config_fsw_right_left.txt", EX / "config_fsw_antisymmetric.txt"


def _text(src, **kw):
    """Config text of ``src`` with other values (None: line left out) and absolute paths."""
    kw = {"structure_file": (EX / "fsw_half.bdf").as_posix(), "aero_deck": (EX / "fsw_half.bdf").as_posix(), **kw}
    out = []
    for ln in src.read_text(encoding="utf-8").splitlines():
        k = ln.split()[0] if ln.split() else ""
        if k in kw:
            val = kw.pop(k)
            if val is None:
                continue
            ln = f"{k} {val}"
        out.append(ln)
    return "\n".join(out + [f"{k} {x}" for k, x in kw.items() if x is not None]) + "\n"


def _write(folder, name, text):
    (folder / name).write_text(text, encoding="utf-8")
    return folder / name


def _codes(text, base):
    return [d.code for d in resolve(parse_text(text, source=base / "case.txt"))[1].diagnostics if d.severity.name == "ERROR"]


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    out = tmp_path_factory.mktemp("pair")
    run_config(SYM, output_dir=out, verbose=False)
    res = read_result(out / "results.txt")
    assert res["status"] == "ok", res.get("error")
    return out, res, read_result(out / "trim_sides.txt")


def test_side_rows():
    both, centre = side_rows({"a": 3.0, "f": 1.0, "s": 2.0}, {"a": 1.0, "f": 5.0, "x": 4.0}, plane={"f"})
    assert both[0] == {"name": "a", "right": 4.0, "left": 2.0, "symmetric": 3.0, "antisymmetric": 1.0}
    assert [(r["name"], r["right"], r["left"]) for r in both[1:]] == [("s", 2.0, 2.0), ("x", 4.0, -4.0)]
    assert centre == [("f", 1.0, 5.0)]


def test_rolling_pull_up_against_nastran(pair):
    """HA144E, 4.8 g with 25 deg aileron: the trim variables of the full-span Nastran model."""
    _, _, d = pair
    x = {r["name"]: r["value"] for r in d["variables"]}
    c = {r["control"]: r for r in d["controls"]}
    assert x["alpha"] == pytest.approx(np.degrees(1.370419e-2), abs=0.02)
    assert c["elev"]["right_deg"] == pytest.approx(np.degrees(8.539610e-2), rel=0.01)
    assert x["beta"] == pytest.approx(np.degrees(-1.823546e-2), rel=0.025)
    assert np.radians(x["roll_rate"]) * 12.192 / (2 * 306.27801) == pytest.approx(0.2600431, rel=0.005)
    assert d["centre_controls"][0]["deg"] == pytest.approx(np.degrees(2.058725e-2), rel=0.005)
    assert (c["elev"]["left_deg"], c["aileron"]["right_deg"], c["aileron"]["left_deg"]) \
        == (c["elev"]["right_deg"], 25.0, -25.0)


def test_sides_are_sum_and_difference_of_the_runs(pair):
    out, res, d = pair
    assert res["summary"]["trim_sides"]["other_config"] == ANTI.name
    assert (d["loads_part"], d["span_part"]) == ("aero + inertia", "aero + inertia")

    def net(path):
        r = read_result(path)
        return {row["station"]: row for row in r["stations"] if row["part"] == "net" and row["method"] == "fsm"}
    s, a = net(out / "loads_trim.txt"), net(out / "cases/other_half/loads_trim.txt")
    for r in d["loads"]:
        st, comp = r["load"].split(".")
        assert r["right"] == pytest.approx(s[st][comp] + a[st][comp], rel=1e-5, abs=1e-2)
        assert r["left"] == pytest.approx(s[st][comp] - a[st][comp], rel=1e-5, abs=1e-2)
    fin = {r["load"]: r["whole"] for r in d["centre_loads"]}
    for comp in ("Fy", "Fz", "Mx"):
        assert fin[f"fin_root.{comp}"] == pytest.approx(2 * (s["fin_root"][comp] + a["fin_root"][comp]), rel=1e-5)
    assert fin["fin_root.Fz"] < -1000.0 and abs(s["fin_root"]["Fy"]) < 1e-6 * abs(fin["fin_root.Fy"])  # weight / air load
    assert {"y", "Mx_right", "Mx_left"} <= set(d["span"][0])


def test_bar_stresses_of_both_sides_against_nastran(pair):
    """HA144E subcase 2, STRESSES IN BAR ELEMENTS of the full-span model (guide PDF page 344): SA-MAX / SB-MAX [psf] of the
    wing bars 110, 120 (right) and 210, 220 (left; here the mirror image of 110, 120) and of the last fuselage bar."""
    out, res, _ = pair
    psf = 0.45359237 * 9.80665 / 0.3048 ** 2
    rows = {s: {r["element"]: r for r in read_result(out / f"element_stress_{s}.txt")["bars"]} for s in ("right", "left")}
    ref = {("right", 110): (1.422708e6, 1.065322e6), ("right", 120): (8.305978e5, 5.265484e5),
           ("left", 110): (2.835362e5, 1.325060e4), ("left", 120): (7.149380e4, 4.004497e5)}
    top = 1.422708e6
    for (side, e), ab in ref.items():
        got = [rows[side][e][k] / psf for k in ("sa_max", "sb_max")]
        assert got == pytest.approx(ab, abs=0.012 * top), (side, e)
    for side in ("right", "left"):                                          # in the symmetry plane: the same bar
        assert rows[side][103]["sb_max"] / psf == pytest.approx(1.288033e6, rel=0.005)
    assert res["summary"]["element_stress_right"]["critical_element"] == 110


def test_nodal_loads_of_both_sides(pair):
    """The whole aircraft: lift equal to weight times load factor, no net force or moment left in the trimmed directions,
    and the force on the right wing equal to the net root load of the right side."""
    out, _, d = pair
    n = read_result(out / "nodal_loads_sides.txt")["nodes"]
    tot = lambda c, side=None: sum(r[c] for r in n if side in (None, r["side"]))   # noqa: E731
    big = max(abs(r["Fz"]) for r in n)
    assert abs(tot("Fz")) < 1e-4 * big and abs(tot("Fy")) < 1e-4 * big
    roll = sum(r["Mx"] + r["y"] * r["Fz"] - r["z"] * r["Fy"] for r in n)
    pitch = sum(r["My"] + r["z"] * r["Fx"] - r["x"] * r["Fz"] for r in n)
    yaw = sum(r["Mz"] + r["x"] * r["Fy"] - r["y"] * r["Fx"] for r in n)
    assert max(abs(roll), abs(pitch), abs(yaw)) < 1e-4 * big * 9.0
    root = {r["load"]: r for r in d["loads"]}["root.Fz"]
    assert tot("Fz", "right") == pytest.approx(root["right"], rel=1e-5)
    assert tot("Fz", "left") == pytest.approx(root["left"], rel=1e-5)
    assert all(r["y"] < 0 for r in n if r["side"] == "left") and all(r["y"] == 0 for r in n if r["side"] == "centre")


def test_station_air_load_of_one_surface():
    """The air load of a station that names surfaces is that of their boxes: the grids beyond a cut outside the whole
    model take exactly the box forces of the wing, not those of the canard and the fin."""
    from flaap import loads_net as LN
    from flaap.launcher import trim_routes
    from flaap.launcher.runner import Output
    from flaap.launcher.specs import _resolve_one
    from flaap.loads import MonitorStation
    import tempfile
    pc = parse_text(_text(SYM), source=EX / "x.txt")
    pc.values.pop("trim_other_half", None)
    w, _ = _resolve_one(pc)
    tr = trim_routes.trim_general(Output(Path(tempfile.mkdtemp()), verbose=False), w, pc.base_dir)
    case, q = tr.half["case"], 0.5 * 1.225 * 306.27801 ** 2
    nm = LN.nodal_mass_model(case)[0]
    cp = np.real(np.asarray(tr.cp)).ravel()
    F, Fa, Fi, _ = LN.trim_free_nodal(None, case, nm, tr, q, {})
    out = {}
    for y, on in ((-1.0, ("caero1100",)), (-1.0, None), (0.0, ("caero1100",))):
        st = MonitorStation("s", [9.144, y, 0.0], [0.0, 1.0, 0.0], surfaces=on)
        rec = LN._static_station_table(nm, [st], F, Fa, Fi, aero_of=lambda s: LN._station_aero(case, nm, s, Fa, cp, q))
        out[y, on] = {r["part"]: r["Fz"] for r in rec}, LN._station_notes(case, nm, [st], cp, q)
    f = cp * case.mesh.area * q
    wing = np.array([s.name == "caero1100" for s in case.mesh.surfaces])[case.mesh.surface_id]
    assert out[-1.0, ("caero1100",)][0]["aero"] == pytest.approx(f[wing].sum(), rel=1e-9)
    assert out[-1.0, None][0]["aero"] == pytest.approx(f.sum(), rel=1e-9)
    r = out[-1.0, ("caero1100",)][0]
    assert r["net"] == pytest.approx(r["aero"] + r["inertia"], rel=1e-9)
    # cut in the plane of the fuselage grids: the wing spline puts part of the load on them, and the file says so
    r, notes = out[0.0, ("caero1100",)]
    assert r["aero"] > 1.1 * f[wing].sum() and any("grids beyond the cut" in n for n in notes)


def test_the_other_half_may_be_the_main_run(tmp_path, pair):
    """The antisymmetric case naming the symmetric one gives the same two sides."""
    cfg = _write(tmp_path, "a.txt", _text(ANTI, trim_other_half=SYM.as_posix()))
    run_config(cfg, output_dir=tmp_path / "o", verbose=False)
    d = read_result(tmp_path / "o" / "trim_sides.txt")
    assert d["antisymmetric_run"] == "this run"
    ref = {r["load"]: r for r in pair[2]["loads"]}
    for r in d["loads"]:
        assert (r["right"], r["left"]) == pytest.approx((ref[r["load"]]["right"], ref[r["load"]]["left"]), rel=1e-5)


def test_a_relative_output_folder_starts_at_the_current_folder(tmp_path, monkeypatch):
    """Not at the folder of the config: that would write results into configs/."""
    from flaap.launcher.main import main
    monkeypatch.chdir(tmp_path)
    (tmp_path / "cfg").mkdir()
    cfg = _write(tmp_path / "cfg", "s.txt", _text(SYM, trim_other_half=None))
    run_config(cfg, output_dir="a", verbose=False)
    assert main(["--config", str(cfg), "--output-dir", "b", "--quiet"]) == 0
    assert (tmp_path / "a/results.txt").is_file() and (tmp_path / "b/results.txt").is_file()
    assert [p.name for p in (tmp_path / "cfg").iterdir()] == ["s.txt"]


def test_config_errors(tmp_path):
    assert not _codes(_text(SYM), EX)
    assert "CFG-TRIM-013" in _codes(_text(SYM, trim_other_half=SYM.as_posix()), EX)                  # same symmetry
    assert "CFG-PATH-001" in _codes(_text(SYM, trim_other_half="nothing_here.txt"), EX)
    flutter = _write(tmp_path, "f.txt", "model flutter\nmode pk\nstructure goland\n")
    assert "CFG-TRIM-013" in _codes(_text(SYM, trim_other_half=flutter.as_posix()), EX)
    both = "model trim\nmode static\nstructure goland\nsymmetry none\ntrim_other_half " + ANTI.as_posix() + "\n"
    assert "CFG-TRIM-013" in _codes(both, EX)


def test_two_flight_conditions_are_refused(tmp_path):
    other = _write(tmp_path, "slow.txt", _text(ANTI, velocity=250.0))
    cfg = _write(tmp_path, "s.txt", _text(SYM, trim_other_half=other.as_posix()))
    run_config(cfg, output_dir=tmp_path / "o", verbose=False)
    r = read_result(tmp_path / "o" / "results.txt")
    assert r["status"] == "error" and r["error_field"] == "trim_other_half"
    assert "speed 306.278 m/s here, 250 m/s in slow.txt" in r["error"]


# ------------------------------------------------------------------------------------------------ spc_set
def test_spc_set_replaces_the_case_control(tmp_path):
    from flaap.io.nastran_fe import build_nastran_fe
    deck = str(EX / "fsw_half.bdf")
    n = {s: build_nastran_fe(deck, spc=s).modes(3).freq_hz for s in (1, 2)}
    own = build_nastran_fe(deck).modes(3).freq_hz                                                   # SPC = 1
    np.testing.assert_allclose(own, n[1])
    assert not np.allclose(n[1], n[2])
    with pytest.raises(InputError, match="no SPC set 7 .*1, 2"):
        build_nastran_fe(deck, spc=7)


def test_spc_set_needs_a_deck_solved_here():
    text = "model modal\nstructure nastran\nstructure_file model.f06\nspc_set 1\n"
    d = [d for d in resolve(parse_text(text))[1].diagnostics if d.field == "spc_set"]
    assert d and "bulk deck" in d[0].message


# ------------------------------------------------------------------------------------------------ centreline fin
@pytest.mark.parametrize("mach", [0.6, 1.4])
def test_centreline_fin_is_still_in_symmetric_motion(mach):
    """A fin in the plane y = 0 of a symmetric half model carries nothing and leaves the wing load as it is."""
    from flaap.aero.gaf import AeroModel, AeroModes
    from flaap.aero.supersonic_panel import SupersonicPanel
    wing = Surface("wing", [0, 0, 0], 1.0, [0.5, 3, 0], 0.8, nchord=4, nspan=6)
    fin = Surface("fin", [0.2, 0, 0], 0.9, [0.6, 0, 1.2], 0.6, nchord=3, nspan=4)
    sol = {}
    for name, surfs in (("wing", [wing]), ("both", [wing, fin])):
        mesh = build_mesh(surfs, "symmetric")
        w = np.where(np.asarray(mesh.surface_id) == 0, 1.0, 0.7)[:, None]
        modes = AeroModes(w, 0.3 * w, w)
        panels = SupersonicPanel(mesh, mach) if mach > 1 else None
        model = AeroModel(mesh, modes, mach, 1.0, dlm=panels)
        sol[name] = model.solve(0.2, gust=False)[2][:, 0]
    n = sol["wing"].size
    np.testing.assert_allclose(sol["both"][n:], 0.0, atol=1e-12 * np.abs(sol["wing"]).max())
    np.testing.assert_allclose(sol["both"][:n], sol["wing"], rtol=1e-9)
