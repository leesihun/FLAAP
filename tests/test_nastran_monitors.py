"""Nastran monitor points (MONPNT1 + AECOMP / AECOMPL) as FLAAP outputs (flaap.io.nastran_monitors,
flaap.loads.MonitorPoint): hand-computed sums on a 2-box / 2-grid model."""
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.sparse as sp

from flaap.io.nastran_monitors import case_monitors, read_monitor_cards, resolve_component
from flaap.loads import (aero_load_matrix, monitor_file_data, monitor_inertia_rows, monitor_views,
                         nodal_load_matrix)

DECK = """\
BEGIN BULK
$ CORD2R 5: x along basic y, z along basic z
CORD2R  5       0       0.      0.      0.      0.      0.      1.
        0.      1.      0.
MONPNT1 MSET    grid 2 set
        345     CSET            0.      1.      0.
AECOMP  CSET    SET1    10
SET1    10      2
MONPNT1 MBOX    box 1002
        123456  CBOX            0.      0.      0.
AECOMP  CBOX    AELIST  20
AELIST  20      1002
MONPNT1 MCAE    all boxes of CAERO1 1001
        3       CCAE            0.      0.      0.
AECOMP  CCAE    CAERO   1001
MONPNT1 MALL    union
        3       CALL            0.      0.      0.
AECOMPL CALL    CSET    CBOX
MONPNT1 MROT    box 1002 in CD 5
        45      CBOX            0.      0.      0.      5
MONPNT3 M3      not supported
        123456  4002    5002    0       1.      0.      0.
ENDDATA
"""


def _case(tmp_path):
    p = tmp_path / "mon.bdf"
    p.write_text(DECK)
    # two boxes (areas 2, 3, normals +z, force points at x = 0.25), two grids at x = 0 below the box centres
    mesh = SimpleNamespace(n=2, area=np.array([2.0, 3.0]), normal=np.array([[0, 0, 1.0], [0, 0, 1.0]]),
                           force_point=np.array([[0.25, 0.5, 0.0], [0.25, 1.5, 0.0]]))
    nodes = np.array([[0.0, 0.5, 0.0], [0.0, 1.5, 0.0]])
    # G_f^T: box j normal force -> Fz and My = -0.25 F at grid j (beam-spline-like transfer)
    G = np.zeros((12, 2))
    for j in range(2):
        G[6 * j + 2, j] = 1.0
        G[6 * j + 4, j] = -0.25
    deck = SimpleNamespace(box_index={1001: 0, 1002: 1}, caero=[{"eid": 1001, "first": 0, "nbox": 2}])
    case = SimpleNamespace(mesh=mesh, modal=SimpleNamespace(nodes=nodes, node_ids=np.array([1, 2])),
                           extra={"force_transfer": sp.csr_matrix(G), "aero_deck": deck}, values={})
    v = {"structure": "nastran", "structure_file": p.name}
    return case, v, tmp_path


def test_read_cards(tmp_path):
    case, v, base = _case(tmp_path)
    d = read_monitor_cards(base / "mon.bdf")
    assert [m.name for m in d.monitors] == ["MSET", "MBOX", "MCAE", "MALL", "MROT"]
    m = d.monitors[0]
    assert (m.axes, m.comp, m.cp, m.cd) == ("345", "CSET", 0, 0) and m.xyz == (0.0, 1.0, 0.0)
    assert d.monitors[-1].cd == 5
    assert resolve_component(d, "CALL") == [("SET1", [10]), ("AELIST", [20])]
    assert d.other == {"MONPNT3": ["M3"]}


def test_hand_sums(tmp_path):
    case, v, base = _case(tmp_path)
    log = []
    mons = {m.name: m for m in case_monitors(case, v, base, log=log.append)}
    assert set(mons) == {"MSET", "MBOX", "MCAE", "MALL", "MROT"}
    assert any("MONPNT3 M3 not computed" in s for s in log)
    # SET1 grid 2 about (0, 1, 0): box 2 (A = 3) through the spline transpose: Fz 3, Mx 0.5*3, My -0.25*3
    T = aero_load_matrix(case.mesh, mons["MSET"].view("aero"))
    assert mons["MSET"].labels == ["MSET.Fz", "MSET.Mx", "MSET.My"]
    np.testing.assert_allclose(T, [[0, 3.0], [0, 1.5], [0, -0.75]], atol=1e-12)
    # AELIST box 1002 about the origin: F = (0, 0, 3) at (0.25, 1.5, 0) -> M = (4.5, -0.75, 0)
    T = aero_load_matrix(case.mesh, mons["MBOX"])
    np.testing.assert_allclose(T[:, 1], [0, 0, 3.0, 4.5, -0.75, 0.0], atol=1e-12)
    np.testing.assert_allclose(T[:, 0], 0.0, atol=1e-12)
    # CAERO 1001: both boxes
    np.testing.assert_allclose(aero_load_matrix(case.mesh, mons["MCAE"]), [[2.0, 3.0]], atol=1e-12)
    # AECOMPL union of the grid set and the box set (each counted once per component: 3 + 3)
    np.testing.assert_allclose(aero_load_matrix(case.mesh, mons["MALL"]), [[0.0, 6.0]], atol=1e-12)
    # CD 5 (x = basic y, y = -basic x): Mx_cd = My_basic = -0.75, My_cd = -Mx_basic = -4.5
    np.testing.assert_allclose(aero_load_matrix(case.mesh, mons["MROT"])[:, 1], [-0.75, -4.5], atol=1e-12)
    # inertia view has no aero rows, aero view no nodal rows
    assert not aero_load_matrix(case.mesh, mons["MSET"].view("inertia")).any()
    assert not nodal_load_matrix(case.modal.nodes, mons["MSET"].view("aero")).any()


def test_inertia_and_file(tmp_path):
    case, v, base = _case(tmp_path)
    mons = case_monitors(case, v, base, log=lambda s: None)
    mset = [m for m in mons if m.name == "MSET"]
    views = monitor_views(mset, True)
    assert [s.part for s in views] == ["aero", "inertia", "total"]
    # nodal mass model: masses 1 and 2 kg (translations), one plunge mode (unit z); ids in reverse order
    nodes = case.modal.nodes[::-1].copy()
    ids = np.array([2, 1])
    M = sp.diags(np.r_[[2.0] * 3, [0.0] * 3, [1.0] * 3, [0.0] * 3])
    Phi = np.zeros((12, 1))
    Phi[[2, 8], 0] = 1.0
    nm = SimpleNamespace(nodes=nodes, node_ids=ids, Phi=Phi, mul_M=lambda X: M @ X, zero=lambda X: X)
    Ti = monitor_inertia_rows(views, nm)
    # -m a of grid 2 (2 kg) about (0, 1, 0): Fz -2, Mx 0.5*(-2), My 0
    np.testing.assert_allclose(Ti[:3], 0.0, atol=1e-12)
    np.testing.assert_allclose(Ti[3:6, 0], [-2.0, -1.0, 0.0], atol=1e-12)
    np.testing.assert_allclose(Ti[6:9, 0], [-2.0, -1.0, 0.0], atol=1e-12)
    # static file: aero + inertia = total, records table per component
    static = {"MSET.Fz.aero": 3.0, "MSET.Fz.inertia": -2.0, "MSET.Fz.total": 1.0}
    d = monitor_file_data(mset, static=static)
    r = [x for x in d["values"] if x["component"] == "Fz"][0]
    assert (r["aero"], r["inertia"], r["total"]) == (3.0, -2.0, 1.0)
    assert d["monitors"][0]["n_grids"] == 1 and d["monitors"][0]["set"] == "SET1"
    t = np.linspace(0.0, 1.0, 11)
    d = monitor_file_data(mset, t=t, get=lambda lab: np.sin(np.pi * t) * (2.0 if lab.endswith(".total") else 1.0))
    pk = [x for x in d["peaks"] if x["part"] == "total" and x["component"] == "Fz"][0]
    assert pk["max"] == pytest.approx(2.0) and pk["t_max"] == pytest.approx(0.5)


def test_off_and_no_deck(tmp_path):
    case, v, base = _case(tmp_path)
    assert case_monitors(case, dict(v, structure="goland"), base, log=lambda s: None) == []
    (tmp_path / "empty.bdf").write_text("BEGIN BULK\nENDDATA\n")
    assert case_monitors(case, dict(v, structure_file="empty.bdf"), base, log=lambda s: None) == []


def test_monitor_points_key():
    from flaap.launcher import parse_text, resolve
    for val, bad in (("off", False), ("auto", False), ("maybe", True)):
        _, rep = resolve(parse_text(f"model gust\nmode discrete\nvelocity 30\nmonitor_points {val}\n"))
        assert any(d.code == "CFG-LOADS-005" for d in rep.diagnostics) == bad
