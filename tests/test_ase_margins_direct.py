"""margins_method direct: control-loop margins on the tabulated GAFs (flaap.ase_direct), against the frequency-domain p-k
of the same table and against the state-space margins."""
import tempfile
from pathlib import Path

import numpy as np
import pytest

from flaap.ase_direct import DirectLoop
from flaap.launcher import run_config
from flaap.launcher.parser import parse_config, parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "configs/ase/ex9/config_goland_margins_vs_speed.txt"
MIMO = ROOT / "configs/ase/ex6/config_goland_mimo_margins.txt"


@pytest.fixture(scope="module")
def plant():
    """(ase, controller, GAF table) of the shipped one-flap case."""
    from flaap.launcher import ase_routes as A
    got = {}

    def grab(ase, ctl, P, **_):
        got["x"] = (ase, ctl, P["table"])
    old, A._m_margins = A._m_margins, grab
    try:
        run_config(CFG, output_dir=tempfile.mkdtemp(), verbose=False)
    finally:
        A._m_margins = old
    return got["x"]


@pytest.mark.parametrize("V", [75.0, 150.0])
def test_gain_margin_is_the_flutter_gain_of_the_same_table(plant, V):
    """The closed loop with the gain at the margin has a root on the imaginary axis at the margin frequency, found by the
    p-k iteration on the same tabulated GAFs (independent of the Nyquist path)."""
    ase, ctl, tab = plant
    m = DirectLoop(ase, tab).cut_margins(V, ctl, ase.commands[0])
    assert m.closed_loop_stable and np.isfinite(m.gm_upper)
    r = ase.flutter_freq(tab, [V], ctl, gain=m.gm_upper).roots[0]
    j = np.argmin(np.abs(r - 1j * m.w_gm))
    assert abs(r[j].real) < 1e-3 * m.w_gm
    assert r[j].imag == pytest.approx(m.w_gm, rel=1e-3)


@pytest.mark.parametrize("V", [75.0, 150.0, 210.0, 270.0])
def test_agrees_with_the_state_space(plant, V):
    ase, ctl, tab = plant
    a, d = ase.cut_margins(V, ctl, ase.commands[0]), DirectLoop(ase, tab).cut_margins(V, ctl, ase.commands[0])
    assert (d.P, d.N_ccw, d.closed_loop_stable) == (a.P, a.N_ccw, a.closed_loop_stable)
    assert d.info["P_from_table"]
    assert d.gm_upper_db == pytest.approx(a.gm_upper_db, abs=0.2)


def test_pole_count_changes_at_the_open_loop_flutter_speed(plant):
    """P from the phase of det Z: 0 below and 2 above the open-loop flutter speed of flutter_freq on the same table."""
    ase, ctl, tab = plant
    pts = ase.flutter_freq(tab, np.linspace(130, 190, 31)).points
    vf = min(p.velocity for p in pts if p.kind == "flutter")
    D = DirectLoop(ase, tab)
    n = [D.loop(V, ctl, ase.commands)[3] for V in (0.995 * vf, 1.005 * vf)]
    assert [i["P"] for i in n] == [0, 2] and all(i["P_from_table"] for i in n)


def test_a_table_made_from_the_fit_gives_the_state_space_margins(plant):
    """With the GAFs of the rational fit itself on a dense k list, both ways are the same system."""
    ase, ctl, tab = plant
    k = np.linspace(0.0, float(tab.k.max()), 400)
    t = type(tab)(k, ase.system.rfa.evaluate(k)[0], None, tab.mach, tab.bref, tab.names)
    m, d = ase.cut_margins(150.0, ctl, ase.commands[0]), DirectLoop(ase, t).cut_margins(150.0, ctl, ase.commands[0])
    assert d.gm_upper == pytest.approx(m.gm_upper, rel=2e-3)
    assert d.w_gm == pytest.approx(m.w_gm, rel=1e-3)


def test_route_and_example(tmp_path):
    r = run_config(MIMO.with_name("config_goland_mimo_margins_direct.txt"), output_dir=tmp_path, verbose=False)["summary"]
    o = run_config(MIMO, output_dir=tmp_path / "rfa", verbose=False)["summary"]
    assert r["margins_method"] == "direct" and o["margins_method"] == "rfa"
    a, b = r["mimo_margins"], o["mimo_margins"]
    assert a["closed_loop_stable"] and a["P"] == b["P"] == 0
    assert a["sigma_min_I_plus_L"] == pytest.approx(b["sigma_min_I_plus_L"], rel=0.05)


def test_messages():
    txt = MIMO.read_text(encoding="utf-8")
    pc = parse_text(txt.replace("method=mdm", "method=fsm") + "\nmargins_method direct\n")
    assert [d.code for d in resolve(pc)[1].diagnostics if d.severity.name == "ERROR"] == ["CFG-ASE-024"]
    pc = parse_config(ROOT / "configs/ase/ex2/config_section_margins.txt")
    pc.values["margins_method"] = "direct"
    assert "CFG-ASE-024" in [d.code for d in resolve(pc)[1].diagnostics]
