"""export: the body panels (mesh, mode shapes, pressures, trimmed forces) next to the aero boxes."""
import numpy as np
import pytest

from flaap.aero.zona6 import rigid_body_modes
from flaap.io.export import body_corner_shapes
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from test_export_unv import _blocks, _values

STEMS = {"aero_bodies", "modes_bodies", "cp_bodies", "trim_bodies"}


@pytest.fixture(scope="module")
def trimmed(tmp_path_factory):
    t = tmp_path_factory.mktemp("bodies")
    run_config("configs/trim/ex13/config_wing_tiptank_loads.txt", output_dir=str(t), verbose=False,
               overrides={"export": "vtk, unv", "plots": "false"})
    return t


def test_every_visual_format_holds_the_bodies(trimmed):
    for ext in ("vtk", "unv"):
        names = {p.name.split(".")[0] for p in (trimmed / "export").rglob(f"*.{ext}")}
        for s in STEMS:
            assert any(n.startswith(s) for n in names), (ext, s, sorted(names))


def test_trimmed_forces_add_up_to_the_body_load_of_the_summary(trimmed):
    f = next(rows for num, rows in _blocks(trimmed / "export" / "trim_bodies.unv")
             if num == 55 and rows[0].startswith("force"))
    v = _values(f, 3)
    n = np.array([v[k][:3] for k in sorted(v)]).reshape(-1, 4, 3)
    assert np.allclose(n, n[:, :1])                              # one value per panel, on its four corners
    b = read_result(trimmed / "results.txt")["summary"]["body_loads"]
    assert n[:, 0, 2].sum() == pytest.approx(b["Fz"], rel=1e-5) and abs(b["Fz"]) > 0.1


def test_corner_displacement_of_a_rigid_pitch_is_exact():
    from flaap.aero.zona6 import body_of_revolution
    bp = body_of_revolution("b", (0.0, 0.0, 0.0), 2.0, 0.2, 8, 8)
    d = body_corner_shapes(bp, rigid_body_modes(bp, 0.5, ("pitch",)))
    assert np.allclose(d[0, :, :, 2], -(bp.corners[:, :, 0] - 0.5), atol=1e-9)
