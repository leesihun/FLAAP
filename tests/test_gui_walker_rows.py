"""tools/gui_cases/common.py: the rows of the Control loop page (sensorN / elementN / actuatorN) are split the way
rows.js splitRow does, so the walker can type them field by field (no Playwright needed)."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def common():
    sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "tools" / "gui_cases")]
    try:
        import common as c
    except ImportError as exc:                                  # playwright not installed
        pytest.skip(str(exc))
    return c


def test_loop_row_split(common):
    pos, f = common._split_row("q45, rot_rate, at=0, 0, 0, axis=0, 1, 0, method=node")
    assert pos == ["q45", "rot_rate"] and f == [("at", "0,0,0"), ("axis", "0,1,0"), ("method", "node")]
    pos, f = common._split_row("FLIP, tf, num=50, den=0.002, 1, 0")
    assert pos == ["FLIP", "tf"] and f == [("num", "50"), ("den", "0.002,1,0")]
    pos, f = common._split_row("err, sum, in=+e4, -dpos, out=FLIP_cmd")
    assert pos == ["err", "sum"] and f == [("in", "+e4,-dpos"), ("out", "FLIP_cmd")]


def test_loop_keys_and_positional_names(common):
    for k in ("sensor1", "element12", "actuator2"):
        assert common.LOOP_KEYS.match(k)
    assert not common.LOOP_KEYS.match("sensors") and not common.LOOP_KEYS.match("actuator_frequency")
    assert common.LOOP_POS["actuator"][:2] == ("control", "order")
    assert callable(common._own_structure) and callable(common._control_fields) and callable(common._body_text)
