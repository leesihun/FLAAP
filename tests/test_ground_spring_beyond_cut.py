"""Section loads of a structure held by a spring to ground outboard of the cut: air + inertia loads outboard of the cut
leave out the force of the spring, so FLAAP must say so (constrained grids: test_support_beyond_cut)."""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

from flaap.loads import (MonitorStation, ground_spring_forces, warn_ground_element_beyond_cut,
                         warn_ground_spring_beyond_cut)

ROOT = Path(__file__).resolve().parents[1]
NODES = np.array([[0.0, y, 0.0] for y in np.linspace(0.0, 2.0, 5)])


def chain(ground=None):
    """Springs in z between neighbours; ``ground`` {node: k}."""
    K = np.zeros((30, 30))
    for i in range(4):
        a, b = 6 * i + 2, 6 * i + 8
        K[a, a] += 1e6; K[b, b] += 1e6; K[a, b] -= 1e6; K[b, a] -= 1e6
    for n, k in (ground or {}).items():
        K[6 * n + 2, 6 * n + 2] += k
    return K


def station(y):
    return MonitorStation("cut", [0.0, y, 0.0], [0.0, 1.0, 0.0], ("Fz", "Mx"))


def share(K, y, clamp=True):
    Phi = np.zeros((30, 1))
    Phi[2::6, 0] = NODES[:, 1]
    R = np.zeros((30, 1))
    if clamp:
        R[2] = (K @ Phi)[2]
    F = ground_spring_forces(NODES, lambda X: K @ X, Phi, K.diagonal())
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        return warn_ground_spring_beyond_cut(NODES, F, R, station(y)), [str(x.message) for x in w], F


def test_force_of_the_spring():
    _, _, F = share(chain({4: 500.0}), 0.9)
    assert F[26, 0] == pytest.approx(500.0 * 2.0, rel=1e-6) and np.count_nonzero(np.abs(F) > 1e-3) == 1
    assert not share(chain(), 0.9)[2].any()                       # springs between two grids are no support


def test_side_of_the_cut():
    K = chain({4: 1e6})
    s, text, _ = share(K, 0.9)
    assert s > 0.5 and len(text) == 1 and "spring to ground outboard" in text[0] and "(0, 2, 0) m" in text[0]
    assert share(K, 0.0)[0] > 0.5                                 # the cut at the clamped root lacks it as well
    assert share(chain({1: 1e6}), 0.9)[0] == 0.0                  # inboard of the cut
    assert share(K, -0.1, clamp=False)[0] == 0.0                  # held by the spring only, all of it outboard: total load


def test_element_outside_the_stiffness_matrix():
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert warn_ground_element_beyond_cut("strut", NODES[4], NODES, station(0.9))
        assert not warn_ground_element_beyond_cut("strut", NODES[1], NODES, station(0.9))
    assert len(w) == 1 and "nonlinear element strut" in str(w[0].message)


@pytest.mark.parametrize("spring, extra, said", [
    ("", "", None),
    ("CELAS2,9001,5000.,331,3", "", "a spring to ground outboard"),
    ("CELAS2,9001,5000.,331,3", "nonlinear1 freeplay celas=9001 gap=0.002 name=strut", "a spring to ground outboard"),
    ("", "nonlinear1 freeplay node=331 comp=3 gap=0.002 k=5000 knom=0 name=strut", "the nonlinear element strut"),
])
def test_gust_loads_of_a_nastran_deck(tmp_path, spring, extra, said):
    from flaap import launcher
    deck = (ROOT / "configs/flutter/ex36/wing_tiptank.bdf").read_text(encoding="utf-8")
    (tmp_path / "w.bdf").write_text(deck.replace("ENDDATA", spring + "\nENDDATA"), encoding="utf-8")
    (tmp_path / "config_a.txt").write_text(
        "model gust\nmode discrete\nstructure nastran\nstructure_file w.bdf\nunits si\nnmodes 4\n"
        "surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 4, 8\nsymmetry symmetric\nmach 0.0\ndensity 1.225\n"
        "velocity 20.0\ngust_velocity 2.0\ngust_gradients 5.0, 8.0, 2\nloads_output true\nplots false\n"
        f"station1 mid, 0.0, 0.7, 0.0, 0.0, 1.0, 0.0\n{extra}\n", encoding="utf-8")
    launcher.run_config(tmp_path / "config_a.txt", output_dir=tmp_path / "out", verbose=False)
    log = (tmp_path / "out" / "log.txt").read_text(encoding="utf-8")
    if said is None:
        assert "to ground outboard" not in log
    else:
        assert said in log


def test_one_message_for_many_stations():
    from flaap.launcher.runner import _merge_station_messages as merge
    a = [f"Station s{i}: a spring outboard of this cut: this cut." for i in (1, 2)]
    assert merge(["x: y", a[0], "Station s1: other", a[1], a[1], "x: z"]) == [
        "x: y", "Stations s1, s2: a spring outboard of each of these cuts: this cut.", "Station s1: other", "x: z"]
