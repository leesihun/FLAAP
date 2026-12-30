"""A mistake in a config file that another config refers to is found by the check before the run."""
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve

EX = Path(__file__).resolve().parents[1] / "configs"


@pytest.mark.parametrize("folder, main, other, code", [
    ("trim/ex22", "config_fsw_right_left.txt", "trim_other_half", "CFG-TRIM-013"),
    ("maneuver/ex9", "config_fsw_canard_doublet.txt", "initial_trim", "CFG-LOADS-011")])
def test_a_misspelt_key_in_the_other_file_is_reported(tmp_path, folder, main, other, code):
    d = EX / folder
    text = (d / main).read_text(encoding="utf-8")
    name = next(r.split()[1] for r in text.splitlines() if r.split()[:1] == [other])

    def errors(t):
        return [x for x in resolve(parse_text(t, d / main))[1].diagnostics if x.severity.name == "ERROR"]

    assert not errors(text)
    ref = (d / name).read_text(encoding="utf-8")
    for r in {w for ln in ref.splitlines() for w in ln.split()[1:2] if (d / w).is_file()}:
        ref = ref.replace(r, (d / r).resolve().as_posix())
    bad = tmp_path / "other.txt"
    for extra, words in (("", None), ("\nvelocty 30\n", "Unknown key 'velocty'")):
        bad.write_text(ref + extra, encoding="utf-8")
        e = errors(text.replace(name, bad.as_posix()))
        if words is None:
            assert not e
        else:
            assert [x.code for x in e] == [code] and "other.txt has an error" in e[0].message and words in e[0].message


@pytest.mark.parametrize("config, key, code", [
    ("gust/ex4/config_goland_table.txt", "gust_profile_file", "CFG-GUST-012"),
    ("modal/ex16/config_gvt_correlation.txt", "test_modes_file", "CFG-IMPORT-001"),
    ("flutter/ex36/config_wing_tiptank_aero_deck.txt", "aero_deck", "CFG-NASTRAN-007"),
    ("flutter/ex7/config_stl_wing_pk.txt", "structure_file", "CFG-STRUCT-005"),
    ("tsd/ex12/config_agard_flow_file.txt", "tsd_mean_file", "CFG-TSD-018"),
    ("tsd/ex12/config_agard_plot3d.txt", "tsd_mean_file", "CFG-TSD-018")])
def test_a_file_of_other_contents_is_found_before_the_run(tmp_path, config, key, code):
    main = EX / config
    rows = main.read_text(encoding="utf-8").splitlines()
    at = next(i for i, r in enumerate(rows) if r.split()[:1] == [key])
    bad = tmp_path / ("x" + Path(rows[at].split()[1]).suffix)
    bad.write_text("hello world\nthis is not a model\n", encoding="utf-8")
    rows[at] = f"{key} {bad.as_posix()}"
    found = [(d.code, d.field) for d in resolve(parse_text("\n".join(rows), main))[1].diagnostics
             if d.severity.name == "ERROR"]
    assert (code, key) in found, found


def test_a_wrong_second_file_is_reported_at_its_own_key(tmp_path):
    from flaap.launcher import builder
    from flaap.launcher.structure_probe import StructureReadError
    main = EX / "modal/ex14/config_abaqus_modal.txt"
    bad = tmp_path / "x.inp"
    bad.write_text("hello world\n", encoding="utf-8")
    text = "\n".join(f"bulk_file {bad.as_posix()}" if r.split()[:1] == ["bulk_file"] else r
                     for r in main.read_text(encoding="utf-8").splitlines())
    pc = parse_text(text, main)
    vals, _ = resolve(pc)
    with pytest.raises(StructureReadError, match="x.inp: none of the 135 printed nodes") as e:
        builder.build_case(vals, pc.base_dir, log=lambda *a: None, need_aero=False)
    assert e.value.key == "bulk_file" and str(tmp_path) not in str(e.value)
