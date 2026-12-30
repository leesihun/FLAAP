"""Studio save: tsd_sections pairs keep their span fractions and section names; only relative files become absolute."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _studio():
    spec = importlib.util.spec_from_file_location("studio_server", ROOT / "studio" / "start_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_tsd_sections_tokens(tmp_path):
    (tmp_path / "sec").mkdir()
    (tmp_path / "sec" / "a.dat").write_text("1 0\n0 0\n1 0\n")
    s = _studio()
    out = s.absolutize_paths("tsd_sections 0.0 sec/a.dat 0.5 naca0012, 1, sec/a.dat\n", tmp_path)
    toks = out.split()[1:]
    a = (tmp_path / "sec" / "a.dat").resolve().as_posix()
    assert toks == ["0.0", a, "0.5", "naca0012,", "1,", a]


def test_thickness_section_tokens(tmp_path):
    """thickness_section / thickness_sectionN: a section file in the list becomes absolute, names and numbers stay."""
    (tmp_path / "a.dat").write_text("1 0\n0 0\n1 0\n")
    s, a = _studio(), (tmp_path / "a.dat").resolve().as_posix()
    out = s.absolutize_paths("thickness_section a.dat\nthickness_section1 wing, a.dat, tip, bevel, 0.02, 0.1\n"
                             "thickness_section2 fin, naca0004\n", tmp_path).splitlines()
    assert out[0].split() == ["thickness_section", a]
    assert out[1].split(None, 1)[1] == f"wing, {a}, tip, bevel, 0.02, 0.1"
    assert out[2].split(None, 1)[1] == "fin, naca0004"
