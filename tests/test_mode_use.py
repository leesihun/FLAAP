"""``modes_select`` / ``modes_omit`` in the response routes (gust, transient, ase, maneuver) and on coupled models."""
from pathlib import Path

import numpy as np
import pytest

from flaap.errors import InputError
from flaap.io.results_txt import parse_txt
from flaap.launcher import builder, parse_text, resolve, run_config
from flaap.models.demo_aircraft import demo_aircraft
from flaap.vn_diagram import G0, gust_alleviation

ROOT = Path(__file__).resolve().parents[1]
GOLAND = """model gust
mode discrete
structure goland
symmetry symmetric
nchord 4
nspan 6
mach 0.0
velocity 100
density 1.225
gust_velocity 10
gust_gradients 20, 40, 2
"""
DEMO = GOLAND.replace("structure goland\nsymmetry symmetric\nnchord 4\nnspan 6\n", "structure demo_aircraft\n")


def _case(text):
    pc = parse_text(text, ROOT / "x.txt")
    v, rep = resolve(pc)
    assert not [d for d in rep.diagnostics if d.severity.name == "ERROR"], rep.diagnostics
    return builder.build_case(v, pc.base_dir, log=lambda *a: None)


@pytest.mark.parametrize("model", ["gust", "transient"])
def test_leaving_out_the_last_mode_is_one_mode_fewer(model):
    text = GOLAND if model == "gust" else GOLAND.replace("model gust\nmode discrete", "model transient\nmode force") \
        .replace("gust_velocity 10\ngust_gradients 20, 40, 2\n", "force1 node 5, z, 100, pulse, 0, 0.1\n")
    pc = parse_text(text + "nmodes 4\nmodes_omit 4\n", ROOT / "x.txt")
    v, _ = resolve(pc)
    a = builder.build_case(v, pc.base_dir, log=lambda *a: None)
    v3 = {k: x for k, x in dict(v, nmodes=3).items() if k != "modes_omit"}
    b = builder.build_case(v3, pc.base_dir, log=lambda *a: None)
    np.testing.assert_allclose(a.M, b.M)
    np.testing.assert_allclose(a.K, b.K)
    np.testing.assert_allclose(a.modes.h_c, b.modes.h_c)
    assert a.names == b.names


def test_coupled_model_keeps_the_chosen_motions():
    ac = demo_aircraft()[0]
    s = ac.select([0, 3])
    assert s.n_rigid == 1 and s.names == [ac.names[0], ac.names[3]]
    np.testing.assert_allclose(s.M, ac.M[np.ix_([0, 3], [0, 3])])
    np.testing.assert_allclose(s.shapes, ac.shapes[:, :, [0, 3]])
    c = _case(DEMO + "modes_omit 2\n")
    assert c.names == ac.names[:1] + ac.names[2:]


def test_wrong_mode_number_names_the_setting():
    with pytest.raises(InputError) as e:
        _case(DEMO + "modes_select 1, 40\n")
    assert e.value.field_name == "modes_select"


def test_built_in_plant_says_the_key_is_not_used():
    text = (ROOT / "configs/ase/ex1/config_section_afs.txt").read_text(encoding="utf-8")
    _, rep = resolve(parse_text(text + "\nmodes_omit 2\n", ROOT / "x.txt"))
    assert [d.field for d in rep.diagnostics if d.code == "CFG-NL-001"] == ["modes_omit"]


def test_rigid_aircraft_gust_against_pratt(tmp_path):
    """Plunge only: the peak load factor of the gust with gradient 12.5 chords is that of the gust load formula of
    14 CFR 23.341 (K_g of ``vn_diagram``), with the mass and the lift slope of the same model."""
    cfg = ROOT / "configs/gust/ex11/config_rigid_aircraft_gust.txt"
    c = _case(cfg.read_text(encoding="utf-8"))
    from flaap.aero.gaf import AeroModel
    slope_area = float(AeroModel(c.mesh, c.modes, 0.0, c.bref).table([0.0], gust=True).Qg[0, 0].real)     # S a
    m, chord, rho, v, u = float(c.M[0, 0]), 1.8288, 1.225, 80.0, 10.0
    n = gust_alleviation(m * G0 / 1.0, rho, chord, slope_area) * rho * u * v * slope_area / (2 * m * G0)  # W/S a = W/(S a)
    run_config(str(cfg), output_dir=str(tmp_path))
    t = parse_txt((tmp_path / "timehist_gust.txt").read_text(encoding="utf-8"))["tables"]["timehist"]
    j = t["columns"].index("etadd:plunge")
    peak = max(float(r[j]) for r in t["rows"]) / G0
    assert n == pytest.approx(2.55, abs=0.01)
    assert peak == pytest.approx(n, rel=0.02)
