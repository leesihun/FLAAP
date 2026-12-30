"""Regression tests of the Studio fixes of 2026-12-28 (validation tutorials with the full configuration shown):
the structure of a Nastran deck is drawn before the steps that complete it, the TRIM card of the deck reaches the
Trim conditions form, and a heavy preview is not cut off."""
import importlib.util
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
V = ROOT / "validation"
HA146D = V / "33_frequency_response_bah_aileron_ha146d" / "input" / "ha146d.bdf"
AEROBEAM = V / "43_trim_ha200ad_aerobeam_nx" / "input" / "aerobeam_sym.bdf"


def _studio():
    spec = importlib.util.spec_from_file_location("studio_server_1228", ROOT / "studio" / "start_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _ha146d(extra=""):
    return ("model transient\nmode frequency\nstructure nastran\n"
            f"structure_file {HA146D.as_posix()}\nunits in_lbf_s\nrigid_body_axes roll\nrigid_modes true\nnmodes 11\n"
            "mach 0.0\ndensity 1.22557\nvelocity 212.344\nk_list 0.001, 0.02, 0.10, 0.50\n" + extra)


def test_unsupported_cards_not_chosen_yet_still_draws_the_structure():
    s = _studio()
    r = s.preview_text(_ha146d(f"aero_deck {HA146D.as_posix()}\n"), None)
    # DMIG / EPOINT stop the deck reader until unsupported_cards is chosen: the structure is drawn all the same,
    # the stop goes to the steps that need it
    assert r["ok"] is True and r["structure"]["n_nodes"] == 12
    assert r["aero"] is None and r["aero_error"]["error_field"] == "unsupported_cards"
    assert "DMIG" in r["aero_error"]["error"]


def test_reference_point_of_the_deck_before_its_panels_are_used():
    s = _studio()
    # roll only (no translation) and no rigid_body_ref: the run takes the point from the deck's AERO card once its
    # panels are used (aero_deck); before that step the Structure step is not an error
    r = s.preview_text(_ha146d("unsupported_cards ignore\n"), None)
    assert r["ok"] is True and r["structure"]["n_nodes"] == 12
    assert r["aero_error"]["error_field"] == "aero_deck"
    assert "Use the CAERO panels of ha146d.bdf" in r["aero_error"]["error"]
    full = s.preview_text(_ha146d(f"unsupported_cards ignore\naero_deck {HA146D.as_posix()}\n"), None)
    assert full["ok"] is True and "aero_error" not in full and full["aero"]["n"] == 58


def test_trim_cards_of_the_deck_in_the_preview():
    s = _studio()
    text = ("model trim\nmode static\nstructure nastran\n"
            f"structure_file {AEROBEAM.as_posix()}\nunits ft_slug_s\naero_deck {AEROBEAM.as_posix()}\naero_deck_trim 1\n"
            "rigid_body_axes plunge, pitch\nrigid_modes true\nunsupported_cards ignore\nmach 0.9\ndensity 1.225\n"
            "velocity 306.28\n")
    r = s.preview_text(text, None)
    t1 = {t["trim"]: t for t in r["deck_trims"]}[1]
    assert t1["keys"]["nz"] == 6.0 and t1["keys"]["trim_free"] == "alpha, elev"


def test_heavy_preview_answers_pending_and_keeps_its_result():
    s = _studio()
    s.PREVIEW_WAIT_S = 0.0                    # every request outlasted: the build goes on, the answer is pending
    text = _ha146d(f"unsupported_cards ignore\naero_deck {HA146D.as_posix()}\n")
    r = s.preview_text(text, None)
    t0 = time.time()
    while r.get("pending") and time.time() - t0 < 120:
        time.sleep(0.5)
        r = s.preview_text(text, None)
    assert r["ok"] is True and r["aero"]["n"] == 58



def test_preview_reuses_the_fe_modes_of_a_bulk_deck():
    import flaap.io.nastran_fe as nfe
    s = _studio()
    orig = nfe.fe_modal_model
    while hasattr(orig, "__wrapped__"):                  # an earlier server instance of this test run wrapped it
        orig = orig.__wrapped__
    calls = []

    def counted(*a, **k):
        calls.append(1)
        return orig(*a, **k)
    nfe.fe_modal_model = s._memo_fe_modal_model(counted)
    try:
        base = _ha146d(f"aero_deck {HA146D.as_posix()}\nunsupported_cards ignore\n")
        a = s.preview_text(base, None)
        b = s.preview_text(base.replace("velocity 212.344", "velocity 200.0"), None)
        # one eigen solution for both texts (and none for "modes in the file": a bulk deck holds no modes)
        assert len(calls) == 1
        assert a["ok"] and b["ok"] and a["structure"] == b["structure"]
        assert a["structure"]["n_modes_available"] is None
        # each use gets its own copy: a change by the builder does not reach the kept result
        m1, _ = nfe.fe_modal_model(str(HA146D), nmodes=11, rigid=True, unsupported="ignore")
        m1.damping[:] = 0.5
        m2, _ = nfe.fe_modal_model(str(HA146D), nmodes=11, rigid=True, unsupported="ignore")
        assert m1 is not m2 and float(abs(m2.damping).max()) != 0.5 and len(calls) == 2
    finally:
        nfe.fe_modal_model = orig


def test_builtin_wing_keeps_its_mirror_image_in_a_job_without_its_own_example():
    s = _studio()
    # no shipped maneuver config uses the Goland wing: the symmetry of the wing still comes with it
    for structure in ("goland", "goland_ctrl"):
        r = s.preset_conditions(structure, "maneuver", "abrupt")
        assert r["values"]["symmetry"] == "symmetric" and r["source"]
    # the demo aircraft is a full model: nothing is added to it
    assert "symmetry" not in s.preset_conditions("demo_aircraft", "flutter", "pk")["values"]


def test_builtin_aircraft_keeps_its_aero_table_range_in_a_job_without_its_own_example():
    s = _studio()
    # with the default kmax 2 / nlag 4 the rational-function fit of the demo aircraft fails the ASE gate;
    # every shipped demo aircraft config that states them uses 1.0 / 8
    values = s.preset_conditions("demo_aircraft", "ase", "flutter_suppression")["values"]
    assert values == {"kmax": "1.0", "nlag": "8"}


def test_an_upload_never_overwrites_a_different_file_of_the_same_name(tmp_path):
    s = _studio()
    s.UPLOADS = tmp_path

    def put(name, text, batch=""):
        tmp = tmp_path / (name + ".part")
        tmp.write_text(text)
        return s.place_upload(tmp, name, batch)

    first = put("wing.bdf", "old")
    assert first == tmp_path / "wing.bdf"
    assert put("wing.bdf", "old") == first                       # the same file again
    second = put("wing.bdf", "new")
    assert second == tmp_path / "wing_2" / "wing.bdf"
    assert first.read_text() == "old" and second.read_text() == "new"
    assert put("wing.bdf", "new") == second                      # and it is found again
    # files picked together end up in one folder, also when only a later one differs
    put("case.inc", "include of another model")
    a = put("main.bdf", "INCLUDE case.inc", "b1")
    b = put("case.inc", "include of this model", "b1")
    assert a == tmp_path / "main.bdf" and b == tmp_path / "case_2" / "case.inc"
    assert (b.parent / "main.bdf").read_text() == "INCLUDE case.inc"
    assert (tmp_path / "case.inc").read_text() == "include of another model"
    assert not list(tmp_path.glob("*.part"))


def test_a_second_run_cannot_start_in_the_folder_of_a_run_still_computing(tmp_path, monkeypatch):
    runs, out = tmp_path / "runs", tmp_path / "out"
    studio = _studio()
    monkeypatch.setattr(studio, "RUNS", runs)
    monkeypatch.setattr(studio, "OUTPUT", out)
    busy = SimpleNamespace(outdir=out / "studio_wing", proc=SimpleNamespace(poll=lambda: None))
    monkeypatch.setattr(studio, "JOBS", {"1": busy})
    with pytest.raises(ValueError, match="still computing"):
        studio.start_job("model modal\n", "wing", None)
    assert not (runs / "wing").exists()
