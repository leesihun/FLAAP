"""Parameter study: study_* keys, the cases made from them, the comparison, and what Studio reads of it."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config
from flaap.launcher import result_names as N
from flaap.launcher import study_routes as R
from flaap.launcher import study_spec as S

ROOT = Path(__file__).resolve().parents[1]
CASE = """model flutter
mode pk
title Small wing
structure goland
symmetry symmetric
nmodes 2
nchord 3
nspan 5
nk 5
kmax 1.0
density 1.225
velocities 60, 260, 41
plots false
"""


def check(extra, base=CASE, folder=ROOT / "tests"):
    pc = parse_text(base + extra, Path(folder) / "case.txt")
    vals, rep = resolve(pc)
    return vals, rep


def errors(rep):
    return [d.message for d in rep.diagnostics if d.severity.value == "error"]


def codes(rep):
    return {d.code for d in rep.diagnostics}


# ----------------------------------------------------------------- values
def test_values_ranges_words_and_repeats():
    assert S.parse_values("0.5, 0.7, 0.8:0.9:3, 0.5") == [0.5, 0.7, 0.8, 0.85, 0.9]
    v = S.parse_values("2:6:3")
    assert v == [2, 4, 6] and all(type(x) is int for x in v)
    assert S.parse_values("1:2:3") == [1, 1.5, 2]
    assert S.parse_values("true, false", "tsd_pml") == [True, False]
    with pytest.raises(ValueError, match="use 2 or more"):
        S.parse_values("0:1:1")
    with pytest.raises(ValueError, match="at most 200"):
        S.parse_values("0:1:500")


def test_file_values_keep_blanks_and_commas():
    files = ["a dir/wing.bdf", "b, c/wing.bdf"]
    text = S.join_values(files)
    assert S.parse_values(text, "structure_file") == files
    assert S.parse_values(S.join_values(files[:1]), "structure_file") == files[:1]
    # the line starts with a quote: the parser must not take the first quoted text for the whole value
    pc = parse_text(f"study_values {S.join_values(files[::-1])}\n", ROOT / "x.txt")
    assert S.path_values(pc.raw_values["study_values"]) == files[::-1]
    assert S.short_paths(["x/a/w.bdf", "x/b/w.bdf"]) == {"x/a/w.bdf": "a/w.bdf", "x/b/w.bdf": "b/w.bdf"}
    assert S.short_paths(["x/a.bdf", "x/b.bdf"]) == {"x/a.bdf": "a.bdf", "x/b.bdf": "b.bdf"}


# ----------------------------------------------------------------- the setting
def test_settings_of_lists_and_rows():
    base = CASE.replace("structure goland", "structure plate") + "plate_tip_le 0.2, 0.5, 0\n" \
        "surface1 wing, 0, 0, 0, 0.3, 0.2, 0.5, 0, 0.2, 3, 5\n"
    for key, place in (("plate_tip_le:x", 0), ("plate_tip_le:1", 0), ("plate_tip_le:y", 1)):
        vals, rep = check(f"study_key {key}\nstudy_values 0.1, 0.3\n", base)
        assert not errors(rep), errors(rep)
        s = vals["_study"]["settings"][0]
        assert (s.key, s.index, s.unit) == ("plate_tip_le", place, "m")
    vals, rep = check("study_key surface1:tip_chord\nstudy_values 0.1, 0.3\n", base)
    s = vals["_study"]["settings"][0]
    assert s.label == "wing: tip chord" and s.unit == "m"
    new = S.apply(vals["_study"]["given"], [s], (0.15,))
    assert new["surface1"][s.index] == 0.15 and vals["_study"]["given"]["surface1"][s.index] == 0.2
    assert "study_key" not in new
    # a field=value row
    s = S.Setting("rotor1:mass", "rotor1", None, "mass", "m", "kg", (2.0,))
    assert S.apply({"rotor1": ["name=prop", "mass=1"]}, [s], (2.0,))["rotor1"] == ["name=prop", "mass=2"]


@pytest.mark.parametrize("extra, words", [
    ("study_key machh\nstudy_values 0.1, 0.2\n", "Did you mean mach?"),
    ("study_key title\nstudy_values a, b\n", "cannot be varied"),
    ("study_key velocities\nstudy_values 1, 2\n", "say which one to vary"),
    ("study_key velocities:9\nstudy_values 1, 2\n", "does not exist"),
    ("study_key surface1:tip_chord\nstudy_values 1, 2\n", "is not in the case"),
    ("study_key mach\n", "its values are missing"),
    ("study_values 1, 2\n", "without a setting to vary"),
    ("study_outputs flutter_pk.velocity\n", "also give the setting to vary"),
    ("study_key density\nstudy_values 1.2, abc\n", "takes numbers"),
    ("study_key mach\nstudy_values 0:0.5:20\nstudy_key2 density\nstudy_values2 1:2:20\n", "400 runs"),
    ("study_key mach\nstudy_values 0, 0.1\nstudy_key2 mach\nstudy_values2 0.2, 0.3\n", "already the first setting"),
    ("study_key spline\nstudy_values ips, nonsense\n", "nonsense"),            # no such choice: an error, no skipped run
    ("study_key alpha\nstudy_values 1, 2\n", "alpha"),                       # PK flutter with the DLM does not read it
])
def test_mistakes_are_errors(extra, words):
    _, rep = check(extra)
    assert any(words in m for m in errors(rep)), errors(rep)


def test_a_refused_value_leaves_the_other_runs():
    vals, rep = check("aero_method dlm\nstudy_key mach\nstudy_values 0.1, 1.3\n")   # the DLM is subsonic
    assert not errors(rep) and "CFG-STUDY-002" in codes(rep)
    assert vals["_study"]["refused"] == [1]
    msg = next(d.message for d in rep.diagnostics if d.code == "CFG-STUDY-002")
    assert "Mach number 1.3" in msg and "left out" in msg
    _, rep = check("aero_method dlm\nstudy_key mach\nstudy_values 1.2, 1.3\n")
    assert errors(rep)                                                        # nothing left to run


def test_line_that_cannot_be_read_stays_an_error():
    vals, rep = check("study_key mach\nstudy_values 0.1, 0.2\n\nnmodes 3\n")   # nmodes twice
    assert any("nmodes" in d.message for d in rep.diagnostics)
    plain = {d.code for d in check("nmodes 3\n")[1].diagnostics}
    assert plain <= codes(rep) | {"CFG-DEFAULT-001"}


def test_offered_settings():
    pc = parse_text(CASE, ROOT / "tests" / "case.txt")
    vals, _ = resolve(pc)
    c = {x["key"]: x for x in S.candidates(pc, vals)}
    assert c["density"]["set"] and c["density"]["now"] == "1.225" and c["density"]["unit"] == "kg/m^3"
    assert "aero_method" in c and "dlm" in c["aero_method"]["words"]
    assert not c["velocities:from"]["offer"] and c["velocities:from"]["also"] == "velocities:1"
    assert not {"title", "model", "output_dir", "plots", "study_key"} & set(c)
    assert not any(k.startswith("plate_") for k in c)                         # another structure's keys
    assert all(x["label"] and "_" not in x["label"] for x in c.values())


# ----------------------------------------------------------------- the text of one run
def test_case_text_of_one_run():
    text = CASE + "output_dir out\nstudy_key density   # varied\nstudy_values 1, 2\nstudy_key2 velocities:to\nstudy_values2 200, 250\n"
    text = text.replace("density 1.225", "density 1.225   # sea level")
    new = S.case_text(text, ROOT / "tests" / "case.txt", {"density": 2.0, "velocities:to": 250}, "One run")
    pc = parse_text(new, ROOT / "tests" / "case.txt")
    assert pc.values["density"] == 2.0 and pc.values["velocities"] == [60, 250, 41]
    assert pc.values["title"] == "One run" and "output_dir" not in pc.values and not S.is_study(pc.values)
    assert "sea level" not in new and "structure goland\n" in new
    # a setting that is not in the text gets a line
    new = S.case_text(CASE, ROOT / "tests" / "case.txt", {"damping": 0.01})
    assert parse_text(new, ROOT / "x.txt").values["damping"] == 0.01
    with pytest.raises(ValueError, match="not in the case"):
        S.case_text(CASE, ROOT / "tests" / "case.txt", {"surface1:tip_chord": 1.0})


# ----------------------------------------------------------------- names of the results
def test_result_names():
    assert N.headline("flutter_pk.velocity", "flutter")[1:] == ("Flutter speed", "m/s") or \
        "Flutter speed" in N.headline("flutter_pk.velocity", "flutter")
    assert N.headline("frequencies_hz:1", "modal") and not N.headline("frequencies_hz:1", "flutter")
    assert N.describe("root_loads.Mx") == ("Root bending moment", "N m")
    assert N.describe("flutter_pk.altitude") == ("Altitude, PK method", "m")
    for path in ("model.nodes", "n_modes", "export.elapsed_s", "density", "tsd_iterations"):
        assert not N.is_result(path), path
    for path in ("flutter_pk.velocity", "load_case.CL", "peak.root.Mx.fsm"):
        assert N.is_result(path), path
    assert N.offered(["peak.root.Mx.fsm", "peak.root.Mx.mdm", "peak.root.Mx.mam", "n_modes"]) == ["peak.root.Mx.fsm"]


def test_flatten_and_choice_of_results():
    flat, notes = R.flatten({"flutter_pk": None, "peak": {"eta:mode 1": 0.5}, "frequencies_hz": [1.0, 2.0],
                             "load_case": {"CL": 0.0}, "warnings": ["x"], "word": "text", "bad": float("nan")})
    assert flat["flutter_pk.velocity"] is None and notes["flutter_pk.velocity"] == "no flutter in the speed range"
    assert flat["peak.eta:mode 1"] == 0.5 and flat["frequencies_hz:2"] == 2.0 and flat["bad"] is None
    assert "word" not in flat and "warnings" not in flat
    runs = [{"status": "ok", "flat": {"load_case.CL": 0.0, "load_case.CDi": 0.01 * i, "peak.eta:mode 1": 1.0 + i}}
            for i in (1, 2)]
    out, _ = R.choose_outputs(runs, "aero")
    paths = [o["path"] for o in out]
    assert "load_case.CDi" in paths and "load_case.CL" not in paths            # zero in every run
    out, msgs = R.choose_outputs(runs, "aero", ("load_case.CL", "load_case.CDj"))
    assert [o["path"] for o in out] == ["load_case.CL"]
    assert "load_case.CDi" in msgs[0]                                         # the similar name
    assert not R.varies([1.0, 1.0 + 1e-12]) and R.varies([1.0, None]) and not R.varies([None, None])


def test_folder_names_differ():
    s = [S.Setting("mach", "mach", None, None, "Mach number", "", (0.5, 0.6))]
    taken = set()
    a, b = R.folder_name(s, (0.5,), taken), R.folder_name(s, (0.5,), taken)
    assert a == "mach_0.5" and b == "mach_0.5_2"


# ----------------------------------------------------------------- a run
@pytest.fixture(scope="module")
def study(tmp_path_factory):
    d = tmp_path_factory.mktemp("study")
    f = d / "case.txt"
    f.write_text(CASE + "aero_method dlm\nstudy_key density\nstudy_values 0.6, 1.225\nstudy_key2 mach\nstudy_values2 0.0, 1.2\n"
                 "output_dir out\n", encoding="utf-8")
    return f, run_config(f, verbose=False)


def test_study_run_equals_separate_runs(study, tmp_path):
    f, r = study
    assert r["status"] == "ok"
    st = read_result(f.parent / "out" / "study.txt", "study")
    assert (st["n_runs"], st["n_ok"]) == (4, 2)
    assert [s["key"] for s in st["settings"]] == ["density", "mach"]
    ok = [row for row in st["runs"] if row["status"] == "ok"]
    assert [row["density"] for row in ok] == [0.6, 1.225]
    assert all(row["note"] for row in st["runs"] if row["status"] != "ok")     # the reason of a run that was left out
    one = tmp_path / "one.txt"
    one.write_text(CASE.replace("density 1.225", "density 0.6") + "output_dir out\n", encoding="utf-8")
    alone = run_config(one, verbose=False)["summary"]["flutter_pk"]["velocity"]
    assert ok[0]["flutter_pk.velocity"] == pytest.approx(alone, rel=1e-6)
    log = (f.parent / "out" / "log.txt").read_text(encoding="utf-8")
    assert "5 computed, 5 used again" in log or "used again" in log
    assert (f.parent / "out" / ok[0]["folder"] / "results.txt").is_file()


def test_resolved_config_runs_again_and_overrides(study, tmp_path):
    f, _ = study
    again = resolve(parse_text((f.parent / "out" / "config_resolved.txt").read_text(encoding="utf-8"), f))[0]
    assert again["_study"]["n_runs"] == 4 and again["_study"]["settings"][0].values == (0.6, 1.225)
    with pytest.raises(ValueError, match="overrides cannot change study_values"):
        run_config(f, verbose=False, output_dir=tmp_path / "o", overrides={"study_values": "1, 2"})


def test_margin_reads_the_case_without_the_study(study):
    from flaap.margin import config_values
    v, _ = config_values(study[0])
    assert v["density"] == 1.225 and "study_key" not in v and "_study" not in v


# ----------------------------------------------------------------- shared aerodynamics
def test_aero_store_limits():
    from flaap.aero import shared as A
    st, x = A.AeroStore(100), np.zeros(5)                                     # 40 bytes each
    st.put("a", 1, x)
    st.put("a", 2, x)
    st.put("a", 3, x)                                                         # no room, and its own group is not emptied
    assert st.get("m", "a", 1) is x and st.get("m", "a", 3) is None and st.bytes == 80
    st.put("b", 1, x)                                                         # the older group goes
    assert st.get("m", "a", 1) is None and st.get("m", "b", 1) is x and st.bytes == 40
    assert st.counts == {"m": [2, 2]}
    assert A.current() is None
    with A.shared() as outer:
        with A.shared() as inner:
            assert inner is outer is A.current()
    assert A.current() is None
    assert A.exact_hash(np.array([0.0])) != A.exact_hash(np.array([-0.0])) != A.exact_hash(0.0)


@pytest.mark.parametrize("extra, mach", [("", 0.3), ("aero_method machbox\n", 1.6)])
def test_same_numbers_with_and_without_the_store(tmp_path, monkeypatch, extra, mach):
    from contextlib import contextmanager

    from flaap.aero.shared import AeroStore
    text = CASE + extra + f"mach {mach}\nstudy_key density\nstudy_values 0.4, 0.8\noutput_dir "
    out = []
    for name in ("with", "without"):
        if name == "without":
            @contextmanager
            def off():
                yield AeroStore()
            monkeypatch.setattr(R, "shared", off)
        f = tmp_path / f"{name}.txt"
        f.write_text(text + name + "\n", encoding="utf-8")
        assert run_config(f, verbose=False)["status"] == "ok"
        st = read_result(tmp_path / name / "study.txt", "study")
        out.append([{k: v for k, v in row.items()} for row in st["runs"]])
        warn = [read_result(tmp_path / name / row["folder"] / "results.txt", "results")["summary"].get("warnings")
                for row in st["runs"]]
        out[-1].append(warn)
    assert out[0] == out[1]
    assert "used again" in (tmp_path / "with" / "log.txt").read_text(encoding="utf-8")


# ----------------------------------------------------------------- Studio
@pytest.fixture()
def server(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("studio_server_study", ROOT / "studio" / "start_studio.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    monkeypatch.setattr(m, "ROOT", tmp_path)
    monkeypatch.setattr(m, "OUTPUT", tmp_path / "output")
    monkeypatch.setattr(m, "RUNS", tmp_path / "studio_runs")
    return m


def test_studio_reads_a_study(server, tmp_path):
    rd = tmp_path / "studio_runs" / "s1"
    rd.mkdir(parents=True)
    cfg = rd / "config_s1.txt"
    out = tmp_path / "output" / "studio_s1"
    cfg.write_text(CASE + f"study_key density\nstudy_values 0.6, 1.225\noutput_dir {out.as_posix()}\n", encoding="utf-8")
    assert run_config(cfg, verbose=False)["status"] == "ok"
    assert server.run_exists("s1")["study"] is True
    folder = read_result(out / "study.txt", "study")["runs"][0]["folder"]
    rel = f"output/studio_s1/{folder}"
    run = server.study_run(rel)
    assert run["study"] == "studio_s1" and run["status"] == "ok" and not run["deletable"]
    assert server.study_run("output/studio_s1") is None and server.study_run("output/../x/cases/y") is None
    case = server.study_case(rel)
    assert "error" not in case, case
    pc = parse_text(case["text"], cfg)
    assert pc.values["density"] == 0.6 and not S.is_study(pc.values) and "." not in case["name"]
    # stopped before results.txt was written: the number of planned runs comes from study.txt
    assert server._planned_runs(out, ["study.txt"]) == 2 and server._planned_runs(out, []) is None
    server.rename_run("studio_s1", "s2")
    text = (tmp_path / "studio_runs" / "s2" / "config_s2.txt").read_text(encoding="utf-8")
    assert "output/studio_s2" in text and "studio_s1" not in text
    assert "error" in server.study_case(rel)                                  # the old name is gone


def test_studio_list_of_settings(server):
    full = CASE + "study_key density\nstudy_values 1, 2\n"
    a, b = server.study_settings(CASE, None), server.study_settings(full, None)
    assert a["max_runs"] == S.MAX_RUNS and [x["key"] for x in a["settings"]] == [x["key"] for x in b["settings"]]
    assert server.study_settings("structure = =\n", None)["settings"] == []
