"""Loads of a trimmed model with a body: the station, nodal and element loads hold the body panels."""
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.builder import body_force_transfer, body_nodal_loads
from flaap.loads import zona6_body_info

EX = Path("configs/trim/ex22").resolve()


@pytest.fixture(scope="module")
def trimmed(tmp_path_factory):
    t = tmp_path_factory.mktemp("body_loads")
    text = (EX / "config_fsw_inlet_thrust.txt").read_text(encoding="utf-8")
    text = text.replace("fsw_half.bdf", (EX / "fsw_half.bdf").as_posix())
    text = re.sub(r"(?m)^(output_dir|body_n_axial|body_n_circ)\s.*$", "", text)
    text += ("\nbody_n_axial 12\nbody_n_circ 8\nloads_output true\nelement_stress true\n"
             "station1 all, -5, 0, 0, 1, 0, 0\nstation2 aft, 9.144, 0, 0, 1, 0, 0\n")
    (t / "c.txt").write_text(text, encoding="utf-8")
    run_config(str(t / "c.txt"), output_dir=str(t / "out"), verbose=False)
    return t / "out"


def test_the_net_loads_of_the_trimmed_model_vanish(trimmed):
    s = read_result(trimmed / "results.txt")["summary"]
    lift = abs(s["body_loads"]["Fz"])
    assert lift > 1000.0                                            # the body carries a real part of the load
    assert abs(s["loads"]["all.Fz"]) < 1e-6 * lift
    assert abs(s["loads"]["all.My"]) < 1e-3 * abs(s["body_loads"]["My"])
    assert s["loads_net"]["equilibrium_residual"] < 1e-3            # nodal loads: spline transpose of wing and body
    warned = str(s.get("warnings"))
    assert "z force" not in warned and "pitching moment" not in warned


def _tube(n=5):
    x = np.linspace(0.0, 4.0, n)
    c = np.array([[a, 0.4 * np.cos(t), 0.4 * np.sin(t)] for a in x[:-1] + 0.5 for t in np.arange(8) * np.pi / 4])
    nodes = np.column_stack([x, np.zeros(n), np.zeros(n)])
    bp = SimpleNamespace(centroid=c, body_id=np.zeros(len(c), int), n=len(c), struct_nodes=[np.arange(n)], attach={})
    return bp, nodes


def test_grids_on_one_line_receive_the_whole_force_and_moment_of_the_body():
    bp, nodes = _tube()
    F = np.random.default_rng(1).normal(size=(bp.n, 3))             # not a body of revolution: a roll moment too
    r = body_nodal_loads(bp, nodes, F)
    got = np.r_[r["F"][:, :3].sum(0), (np.cross(nodes, r["F"][:, :3]) + r["F"][:, 3:]).sum(0)]
    assert got == pytest.approx(np.r_[F.sum(0), np.cross(bp.centroid, F).sum(0)], abs=1e-9)
    assert body_force_transfer(bp, nodes)[1].all() and not np.any(r["unattached_force"])


def test_a_cut_along_the_body_axis_takes_the_load_with_the_line_of_grids():
    bp, nodes = _tube()
    bp.interior = None
    zm = SimpleNamespace(bodies=bp, interior=np.zeros(3, bool), body_cp=np.zeros((1, bp.n, 1)),
                         body_cpg=None, bm=None)
    a = zona6_body_info(zm, nodes)["anchor"]
    assert np.allclose(a[:, 0], bp.centroid[:, 0]) and not np.any(a[:, 1:])


def test_a_body_that_moves_with_the_modes_belongs_to_the_structure():
    bp, _ = _tube()
    bp.struct_nodes = [np.zeros(0, int)]
    zm = SimpleNamespace(bodies=bp, interior=np.zeros(3, bool), body_cp=np.zeros((1, bp.n, 1)), body_cpg=None,
                         bm=SimpleNamespace(d=np.zeros((bp.n, 3, 1))))
    assert not zona6_body_info(zm, None)["on_structure"].any()
    zm.bm.d[:, 2, 0] = 1.0
    assert zona6_body_info(zm, None)["on_structure"].all()
