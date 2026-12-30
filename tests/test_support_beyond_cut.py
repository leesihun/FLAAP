"""Station loads of a structure that is supported on both sides of the cut: aero + inertia outboard of the cut is not
the internal load there (the reaction of the outer support is missing), so FLAAP must say so."""
from __future__ import annotations

import warnings

import numpy as np
import pytest

from flaap.loads import MonitorStation, warn_support_beyond_cut

NODES = np.array([[0.0, y, 0.0] for y in np.linspace(0.0, 2.0, 11)])


def reactions(**fz):
    """(66, 2) support forces of two modes: ``n0=(a, b)`` is Fz of node 0 in modes 1 and 2."""
    R = np.zeros((66, 2))
    for k, x in fz.items():
        R[6 * int(k[1:]) + 2] = x
    return R


def station(y, **kw):
    return MonitorStation("cut", [0.0, y, 0.0], [0.0, 1.0, 0.0], ("Fz", "Mx"), **kw)


def said(R, st):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        share = warn_support_beyond_cut(NODES, R, st)
    return share, [str(x.message) for x in w]


def test_support_on_both_sides_is_reported():
    share, text = said(reactions(n0=(3.0, 1.0), n10=(1.0, 1.0)), station(0.5))
    assert share == pytest.approx(0.5)
    assert len(text) == 1 and "also supported outboard" in text[0] and "(0, 2, 0) m" in text[0]


@pytest.mark.parametrize("R, y", [
    (reactions(n0=(3.0, 1.0)), 0.5),                    # clamped root only
    (reactions(n0=(3.0, 1.0), n10=(1.0, 1.0)), -0.1),   # every support outboard: the total load
    (reactions(n0=(3.0, 1.0), n10=(1.0, 1.0)), 0.0),    # the cut runs through the root support itself: see below
    (np.zeros((66, 2)), 0.5),                           # free
])
def test_no_warning(R, y):
    share, text = said(R, station(y))
    if y == 0.0:                                        # the root support is at the cut, only the outer one counts
        assert share == 0.0
    assert not text


def test_plate_wing_with_a_supported_tip(tmp_path):
    from flaap import launcher
    base = ("model trim\nmode loads\nstructure plate\nplate_root_le 0,0,0\nplate_root_chord 0.3\nplate_tip_le 0,1.0,0\n"
            "plate_tip_chord 0.3\nplate_nchord 4\nplate_nspan 10\nthickness 0.006\nyoung 70e9\npoisson 0.3\n"
            "material_density 2700\nnmodes 6\nsurface1 wing, 0,0,0, 0.3, 0, 1.0, 0, 0.3, 4, 8\nsymmetry symmetric\n"
            "mach 0.0\ndensity 1.225\nvelocity 30\nnz 1.0\nlift_mass 6.0\nflexible true\nplots false\n"
            "station1 root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0\nloads_output true\n")
    for name, sup, hit in (("one", "root clamped", False), ("two", "root clamped, tip simple", True)):
        d = tmp_path / name
        d.mkdir()
        (d / "config_a.txt").write_text(base + f"plate_supports {sup}\n", encoding="utf8")
        launcher.run_config(d / "config_a.txt", output_dir=d / "out", verbose=False)
        assert ("also supported outboard" in (d / "out" / "log.txt").read_text(encoding="utf8")) is hit
