"""``gaf_replace_file``: the user's own QHH / QHC / QHG or single entries in place of the computed ones (consistency
checks: the matrices FLAAP computed, written to a file and read back, give the same run)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.aero.gaf import GAFTable
from flaap.aero.gaf_replace import read_blocks, replace
from flaap.errors import InputError
from flaap.io.op4 import write_op4
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
FLUTTER = ROOT / "configs/flutter/ex54/config_wing_tiptank_fuel_burnt.txt"
KS = [0.0, 0.1, 0.4]


def _table(n=3, names=None, seed=1):
    r = np.random.default_rng(seed)
    Q = r.normal(size=(3, n, n)) + 1j * r.normal(size=(3, n, n))
    return GAFTable(np.array(KS), Q, Q[:, :, 0] * 0.3, 0.5, 1.0, names or [f"mode{i + 1}" for i in range(n)])


def _case(tab, ns, extra=None, modal=None):
    return SimpleNamespace(M=np.eye(ns), modal=modal, modes=SimpleNamespace(names=tab.names), extra=extra or {})


def _modal(shapes, omega):
    n = shapes.shape[1]
    return SimpleNamespace(nodes=np.zeros((len(shapes) // 6, 3)), node_ids=np.arange(1, len(shapes) // 6 + 1),
                           dof_vectors=lambda: shapes, omega=np.asarray(omega, float), nmodes=n,
                           labels=[f"MODE {i + 1}" for i in range(n)])


def _op4(path, tab, ns, nc=0, letter="S", k=range(3), factor=1.0):
    m = {}
    for i in k:
        m[f"QHH{letter}01{i + 1:02d}"] = tab.Q[i, :ns, :ns] * factor
        m[f"QHG{letter}01{i + 1:02d}"] = tab.Qg[i, :ns, None] * factor
        if nc:
            m[f"QHC{letter}01{i + 1:02d}"] = tab.Q[i, :ns, ns:ns + nc] * factor
    write_op4(path, m)
    return path


def test_whole_matrices_without_a_mode_file(tmp_path):
    a, b = _table(3, ["m1", "m2", "flap"], 1), _table(3, ["m1", "m2", "flap"], 2)
    bl = read_blocks(_op4(tmp_path / "q.op4", b, 2, 1), KS)
    new, rep = replace(a, bl, _case(a, 2), symmetry="symmetric", controls=["flap"], scale=2.0)
    assert np.allclose(new.Q[:, :2], 2 * b.Q[:, :2], rtol=1e-6)
    assert np.allclose(new.Qg[:, :2], 2 * b.Qg[:, :2], rtol=1e-6)
    assert np.allclose(new.Q[:, 2], a.Q[:, 2])                    # hinge-moment row: computed
    assert set(rep.kinds) == {"QHH", "QHC", "QHG"} and rep.change > 0
    assert not np.shares_memory(new.Q, a.Q)


def test_one_frequency_and_single_entries(tmp_path):
    a = _table(3, ["m1", "m2", "flap"])
    f = tmp_path / "t.txt"
    f.write_text("table gaf\nmach k row column re im\n0.5 0.1 1 2 7.0 -1.0\n0.5 0.1 2 flap 3.0 0.5\n0.5 0.4 1 gust 2.0 0.0\n"
                 "0.8 0.1 1 1 9.0 9.0\nend\n")
    new, rep = replace(a, read_blocks(f), _case(a, 2))
    want, wg = a.Q.copy(), a.Qg.copy()
    want[1, 0, 1], want[1, 1, 2], wg[2, 0] = 7 - 1j, 3 + 0.5j, 2.0
    assert np.allclose(new.Q, want) and np.allclose(new.Qg, wg)
    assert rep.entries == 3 and rep.skipped_mach == {0.8}


def test_spline_cache_is_not_kept(tmp_path):
    a = _table(2)
    a._splines()
    f = tmp_path / "t.txt"
    f.write_text("table gaf\nk row column re im\n0.1 1 1 50.0 0.0\nend\n")
    new, _ = replace(a, read_blocks(f), _case(a, 2))
    new._splines()
    assert np.isclose(new._spl(0.1)[0, 0], 50.0) and not np.isclose(a._spl(0.1)[0, 0], 50.0)


def test_modes_turned_and_reordered_by_the_case(tmp_path):
    """The case uses modes 3 and a turned pair (1, 2) of a four-mode file."""
    r = np.random.default_rng(5)
    P = r.normal(size=(24, 4))
    c, s = np.cos(0.4), np.sin(0.4)
    T = np.array([[c, -s, 0], [s, c, 0], [0, 0, -1.0], [0, 0, 0]])
    fm, cm = _modal(P, [5, 5, 9, 12]), _modal(P @ T, [5, 5, 9])
    file, a = _table(4, seed=3), _table(4, ["a", "b", "c", "flap"], 4)
    case = _case(a, 3, {"file_modal": fm}, cm)
    new, _ = replace(a, read_blocks(_op4(tmp_path / "q.op4", file, 4), KS), case, symmetry="symmetric")
    assert np.allclose(new.Q[:, :3, :3], T.T @ file.Q @ T, rtol=1e-5, atol=1e-6)
    assert np.allclose(new.Qg[:, :3], file.Qg @ T, rtol=1e-5, atol=1e-6)
    assert np.allclose(new.Q[:, :, 3], a.Q[:, :, 3])
    f = tmp_path / "t.txt"                                        # one entry in the coordinates of the file
    f.write_text("table gaf\nk row column re im\n0.1 1 2 4.0 0.0\nend\n")
    new, _ = replace(a, read_blocks(f), case)
    Ti = np.linalg.inv(T[:3])
    q0, q1 = Ti.T @ a.Q[1, :3, :3] @ Ti, Ti.T @ new.Q[1, :3, :3] @ Ti
    q0[0, 1] = 4.0
    assert np.allclose(q0, q1)


def test_more_file_modes_than_case_modes(tmp_path):
    """A case mode that mixes two modes of the file: complete matrices work, a single entry is refused."""
    P = np.random.default_rng(6).normal(size=(24, 2))
    T = np.array([[0.6], [0.8]])
    a, file = _table(1), _table(2, seed=8)
    case = _case(a, 1, {"file_modal": _modal(P, [5, 5])}, _modal(P @ T, [5]))
    new, _ = replace(a, read_blocks(_op4(tmp_path / "q.op4", file, 2), KS), case)
    assert np.allclose(new.Q, T.T @ file.Q @ T, rtol=1e-6) and np.allclose(new.Qg, file.Qg @ T, rtol=1e-6)
    f = tmp_path / "t.txt"
    f.write_text("table gaf\nk row column re im\n0.1 1 1 4.0 0.0\nend\n")
    with pytest.raises(InputError, match="Single entries"):
        replace(a, read_blocks(f), case)


def test_messages(tmp_path):
    a = _table(2)
    q = _op4(tmp_path / "q.op4", a, 2)
    with pytest.raises(InputError, match="is not given") as e:
        read_blocks(q)
    assert e.value.field_name == "gaf_replace_k"
    with pytest.raises(InputError, match="does not compute") as e:
        replace(a, read_blocks(q, [0.0, 0.1, 0.5]), _case(a, 2))
    assert e.value.field_name == "k_list" and "0.5" in e.value.hint
    with pytest.raises(InputError, match="has 2 modes; this case has 3"):
        replace(_table(3), read_blocks(q, KS), _case(_table(3), 3))
    new, rep = replace(a, read_blocks(q, KS), _case(a, 2), symmetry="antisymmetric")
    assert new is a and "other symmetry" in rep.notes[0]
    w = tmp_path / "w.op4"
    write_op4(w, {"KHH": np.eye(2)})
    with pytest.raises(InputError, match="none is a generalized aerodynamic matrix"):
        read_blocks(w, KS)
    f = tmp_path / "t.txt"
    f.write_text("table gaf\nk row column re im\n0.1 1 rudder 4.0 0.0\nend\n")
    with pytest.raises(InputError, match="neither a mode number"):
        replace(a, read_blocks(f), _case(a, 2))


def test_preflight(tmp_path):
    def codes(extra):
        _, rep = resolve(parse_text(FLUTTER.read_text(encoding="utf-8") + "\n" + extra))
        return {d.code for d in rep.diagnostics}
    assert "CFG-AERODB-026" in codes("gaf_replace_k 0, 0.1")
    assert "CFG-AERODB-029" in codes("gaf_replace_file nowhere.op4")
    q = _op4(tmp_path / "q.op4", _table(2), 2).as_posix()
    assert "CFG-AERODB-029" in codes(f"gaf_replace_file {q}")
    assert "CFG-AERODB-028" in codes(f"gaf_replace_file {q}\ngaf_replace_k 0, 0.1, 0.1")
    assert not {c for c in codes(f"gaf_replace_file {q}\ngaf_replace_k 0, 0.1, 0.4") if c.startswith("CFG-AERODB-02")}


def _capture(monkeypatch, store):
    from flaap.launcher import runner
    plain = runner._gaf_table

    def keep(out, case, keep_cp=True):
        t = plain(out, case, keep_cp)
        if not case.extra.get("_gaf_replace_inner"):
            store.append((t, case))
        return t
    monkeypatch.setattr(runner, "_gaf_table", keep)


def test_flutter_with_its_own_matrices(tmp_path, monkeypatch):
    got = []
    _capture(monkeypatch, got)
    small = dict(surface1=["wing", 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 5, 8], nk=6, body_n_axial=10, body_n_circ=8)
    run_config(FLUTTER, output_dir=tmp_path / "a", verbose=False, overrides=small)
    tab, case = got[0]
    ns = case.nstruct
    ks = ", ".join(f"{k:.12g}" for k in tab.k)
    L = np.linalg.lstsq(case.extra["file_modal"].dof_vectors(), case.modal.dof_vectors()[:, :ns], rcond=None)[0]
    Li = np.linalg.inv(L)                                          # matrices in the modes of the file
    own = {}
    for i in range(len(tab.k)):
        own[f"QHHS01{i + 1:02d}"] = Li.T @ tab.Q[i, :ns, :ns] @ Li
    write_op4(tmp_path / "own.op4", own)
    run_config(FLUTTER, output_dir=tmp_path / "b", verbose=False,
               overrides=dict(small, gaf_replace_file=str(tmp_path / "own.op4"), gaf_replace_k=[float(x) for x in ks.split(",")]))
    assert np.allclose(got[-1][0].Q, tab.Q, rtol=1e-5, atol=1e-6 * np.abs(tab.Q).max())
    a, b = (read_result(tmp_path / d / "results.txt") for d in "ab")
    assert b["status"] == "ok" and b["summary"]["gaf_replaced"].startswith("QHH at 6 of 6 k") and b["summary"]["gaf_replaced_change"] < 1e-5
    _same(a["summary"], b["summary"], 1e-5)


def _same(a, b, tol):
    n = 0
    for k, x in a.items():
        if isinstance(x, dict):
            n += _same(x, b[k], tol) if x and k in b else 0
        elif isinstance(x, float) and "time" not in k:
            assert np.isclose(x, b[k], rtol=tol, atol=1e-9), k
            n += 1
    return n


def test_control_and_gust_columns_in_a_closed_loop(tmp_path, monkeypatch):
    cfg = ROOT / "configs/ase/ex7/config_goland_general_gla.txt"
    got = []
    _capture(monkeypatch, got)
    run_config(cfg, output_dir=tmp_path / "a", verbose=False)
    tab, case = got[0]
    ns, j = case.nstruct, tab.names.index("flap")
    a = read_result(tmp_path / "a/results.txt")["summary"]
    for f, name in ((1.0, "b"), (0.0, "c")):
        m = {}
        for i in range(len(tab.k)):
            m[f"QHHS01{i + 1:02d}"], m[f"QHGS01{i + 1:02d}"] = tab.Q[i, :ns, :ns], tab.Qg[i, :ns, None]
            m[f"QHCS01{i + 1:02d}"] = f * tab.Q[i, :ns, [j]].T
        write_op4(tmp_path / f"{name}.op4", m)
        run_config(cfg, output_dir=tmp_path / name, verbose=False,
                   overrides=dict(gaf_replace_file=str(tmp_path / f"{name}.op4"), gaf_replace_k=[float(k) for k in tab.k]))
    b, c = (read_result(tmp_path / n / "results.txt")["summary"] for n in "bc")
    assert _same(a, {**a, **b}, 1e-6) > 10
    assert np.isclose(c["V_f_open"], a["V_f_open"], rtol=1e-6)
    assert abs(c["V_f_closed"] - a["V_f_closed"]) > 1.0            # a flap without air loads: only its inertia is left
