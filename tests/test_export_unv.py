"""export unv: meshes and results as I-DEAS universal files."""
import numpy as np
import pytest

from flaap.io.unv import read_unv_modal, scan_unv, write_unv_fields
from flaap.launcher import run_config

CFG = """model flutter
mode pk
structure goland
symmetry symmetric
nmodes 3
mach 0
nchord 4
nspan 6
kmax 1
nk 6
density 1.225
velocities 100, 200, 11
plots false
"""


def _blocks(path):
    """[(dataset number, lines)] of a universal file."""
    out, cur = [], None
    for ln in open(path, encoding="ascii"):
        ln = ln.rstrip("\n")
        if ln == "    -1":
            if cur is None:
                cur = []
            else:
                out.append((int(cur[0]), cur[1:]))
                cur = None
        else:
            cur.append(ln)
    assert cur is None
    return out


def _values(rows, nv):
    """{node: values} of the data records of a dataset 55."""
    n = 1 + (nv + 5) // 6
    d = rows[8:]
    return {int(d[i]): [float(x[j:j + 13]) for x in d[i + 1:i + n] for j in range(0, len(x), 13)] for i in range(0, len(d), n)}


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    t = tmp_path_factory.mktemp("unv")
    (t / "c.txt").write_text(CFG + "export unv, vtk\n", encoding="utf-8")
    run_config(str(t / "c.txt"), output_dir=str(t / "a"), verbose=False)
    return t


def test_files_and_registration(runs):
    ex = runs / "a" / "export"
    stems = {p.stem for p in ex.glob("*.unv")}
    vtk = {p.stem.rsplit("_", 1)[0] if p.stem[-4:].isdigit() else p.stem for p in ex.glob("*.vtk")}
    assert {"aero_mesh", "modes_struct", "modes_aero"} <= stems and stems == vtk
    assert "modes_struct.unv" in (runs / "a" / "results.txt").read_text(encoding="utf-8")


def test_modes_can_be_used_as_a_structure_file(runs):
    from flaap.models.goland import goland_modal
    ref = goland_modal(3)
    p = str(runs / "a" / "export" / "modes_struct.unv")
    m = read_unv_modal(p)
    m = m[0] if isinstance(m, tuple) else m
    assert m.freq_hz == pytest.approx(ref.freq_hz, rel=1e-5)
    assert m.gen_mass == pytest.approx(ref.gen_mass, rel=1e-5)
    assert np.allclose(m.nodes, ref.nodes) and np.allclose(m.shapes, ref.shapes, atol=1e-5 * abs(ref.shapes).max())
    (runs / "b.txt").write_text(CFG.replace("structure goland", f"structure unv\nstructure_file {p}\nsurface1 w, 0, 0, 0, 1.8288, 0, 6.096, 0, 1.8288, 4, 6"), encoding="utf-8")
    from flaap.io.results_txt import read_result
    run_config(str(runs / "b.txt"), output_dir=str(runs / "b"), verbose=False)
    a, b = (read_result(runs / x / "results.txt") for x in "ab")
    assert b["status"] == "ok", b["error"]
    va, vb = (r["summary"]["flutter_pk_boundary"]["V_tas"] for r in (a, b))
    assert vb == pytest.approx(va, rel=1e-3)                         # beam spline against the spline of loose nodes


def test_box_pressures_stand_on_the_nodes_of_their_box(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0]], float)      # two boxes share an edge
    quads = [[0, 3, 4, 1], [1, 4, 5, 2]]
    steps = [{"time": 0.25, "label": "k = 0.25", "cell": {"dCp_re": np.array([1.5, -2.0]), "box_id": np.array([1, 2])},
              "point": {"h": np.arange(6.0)}}]
    b = _blocks(write_unv_fields(tmp_path / "x.unv", "t", pts, steps, quads=quads, prop=[1, 3], time_name="k"))
    assert [n for n, _ in b] == [164, 2411, 2412, 55, 55]
    assert len(b[1][1]) == 2 * 8                                    # eight nodes: none is shared
    el = b[2][1]
    assert [int(x) for x in el[2].split()][:3] == [2, 94, 3]
    d = {rows[0].split(":")[0]: rows for n, rows in b if n == 55}
    assert set(d) == {"dCp_re", "h"}                                # ids are not results
    v, h = _values(d["dCp_re"], 1), _values(d["h"], 1)
    for e, (val, q) in enumerate(zip((1.5, -2.0), quads)):
        nodes = [int(x) for x in el[2 * e + 1].split()]
        assert [v[n] for n in nodes] == [[val]] * 4
        assert [h[n][0] for n in nodes] == [float(i) for i in q]
    assert [int(x) for x in d["dCp_re"][5].split()] == [1, 5, 1, 18, 2, 1]
    assert float(d["dCp_re"][7]) == 0.25


def test_time_steps_and_missing_values(tmp_path):
    u = np.zeros((3, 3))
    u[1, 2], u[2, 0] = 0.5, np.nan
    s = [{"time": 0.1 * j, "label": f"t{j}", "point": {"displacement": u * j, "rotation": u * 0}} for j in (1, 2)]
    p = write_unv_fields(tmp_path / "y.unv", "t", np.eye(3), s, lines=[[0, 1], [1, 2]], node_ids=[11, 7, 30], time_name="t")
    b = [rows for n, rows in _blocks(p) if n == 55]
    assert len(b) == 2 and [int(x) for x in b[0][5].split()] == [1, 4, 3, 8, 2, 6]
    assert float(b[1][7]) == pytest.approx(0.2)
    v = _values(b[1], 6)
    assert set(v) == {11, 7} and v[7] == [0, 0, 1.0, 0, 0, 0]       # node 30 has no value
    assert any("analysis type 4" in str(x) for x in scan_unv(p).skipped)


def test_a_trimmed_free_airplane_is_exported(tmp_path):
    from pathlib import Path
    from flaap.io.results_txt import read_result
    cfg = Path(__file__).resolve().parents[1] / "configs/trim/ex22/config_fsw_inlet_thrust.txt"
    run_config(str(cfg), output_dir=str(tmp_path), verbose=False, overrides={"export": "unv"})
    r = read_result(tmp_path / "results.txt")
    assert r["summary"]["export"]["formats"] in (["unv"], "unv") and "export_error" not in r["summary"]
    assert (tmp_path / "export" / "modes_struct.unv").exists()
