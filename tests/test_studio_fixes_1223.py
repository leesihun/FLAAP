"""Studio fixes of 2026-12-23 (items k, l, m of validation/research/run_2026-12-22/FIX_BRIEF.md)."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "studio" / "web" / "js"


def _studio():
    spec = importlib.util.spec_from_file_location("studio_server_1223", ROOT / "studio" / "start_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


CFG = ("model tsd\nmode steady\nsymmetry symmetric\n"
       "surface1 wing, 0, 0, 0, 0.14, 0.06, 0.07, 0, 0.046, 12, 8\nmach 0.892\nalpha 0.2\n"
       "tsd_sections 0 sec.dat 1 sec.dat\ntsd_nx 24\ntsd_ny 8\n")


def test_new_case_relative_section_file_is_found_in_the_one_base(tmp_path):
    """k: a relative tsd_sections file of a new case is looked up in studio_runs/ (the one base, as the preview and
    the run take it): without the file the check says so, with it the check passes."""
    s = _studio()
    s.RUNS = tmp_path
    missing = [d["code"] for d in s.validate_text(CFG, None)["diagnostics"] if d["severity"] == "error"]
    assert "CFG-TSD-008" in missing
    (tmp_path / "sec.dat").write_text("".join(f"{x:.3f} {0.02 * (1 - x):.4f}\n" for x in (1, .8, .6, .4, .2, 0)) +
                                      "".join(f"{x:.3f} {-0.02 * (1 - x):.4f}\n" for x in (0, .2, .4, .6, .8, 1)))
    ok = [d["code"] for d in s.validate_text(CFG, None)["diagnostics"] if d["severity"] == "error"]
    assert "CFG-TSD-008" not in ok


def test_section_file_is_told_from_a_model_file(tmp_path):
    """k: the Upload button of the section field relies on the same x z sniff the file lists use."""
    s = _studio()
    sec = tmp_path / "a.dat"
    sec.write_text("".join(f"{i / 10:.3f} {0.01 * i:.4f}\n" for i in range(10)))
    other = tmp_path / "b.dat"
    other.write_text("GRID 1 0 0 0 0 0 0\nGRID 2 1 0 0\n" * 4)
    assert s._is_section_file(sec) and not s._is_section_file(other)


def test_tsd_view_draws_the_lower_surface_and_the_true_iteration_count():
    """l: results_tab.js renderTsd: cp_lower dashed, iterations = tsd_mean_iterations (residuals[0] is the start)."""
    src = (WEB / "results_tab.js").read_text(encoding="utf-8")
    i = src.index("async function renderTsd")
    body = src[i:i + 9000]
    assert "d.cp_lower[j]" in body and "tsd_mean_iterations" in body and "residuals || []).length - 1" in body
    assert "stat('iterations', String(itN))" in body


def test_plan_view_refits_a_tiny_wing():
    """m: a wing typed at 0.07 m span is refitted (editor.fitIfTiny, called from liveChange for a surface edit)."""
    ed = (WEB / "editor.js").read_text(encoding="utf-8")
    mt = (WEB / "model_tab.js").read_text(encoding="utf-8")
    assert "fitIfTiny()" in ed and "0.1 * Math.min(w, h)" in ed
    assert "editor.fitIfTiny()" in mt[mt.index("const liveChange"):mt.index("const liveChange") + 900]
