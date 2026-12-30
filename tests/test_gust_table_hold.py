"""Tabulated gust: the value after the last row (``after hold`` | zero, default)."""
import numpy as np
import pytest

from flaap.gust_shapes import profile_from_values

HEAD = "abscissa time\n{}table gust\nt w\n0.0 0.0\n0.1 1.0\n0.5 1.0\nend\n"


def _prof(tmp_path, line=""):
    (tmp_path / "g.txt").write_text(HEAD.format(line), encoding="utf-8")
    return profile_from_values({"gust_shape": "table", "gust_profile_file": "g.txt"}, tmp_path)


def test_hold_keeps_the_last_value_without_a_second_gust(tmp_path):
    t = np.linspace(0.0, 1.0, 1001)
    w, wd, jump = _prof(tmp_path, "after hold\n")(t, 10.0, 0.0, 2.0)
    assert jump == 0.0 and np.all(w[t > 0.1] == 2.0)
    assert np.allclose(wd[t > 0.102], 0.0, atol=1e-9)


def test_default_is_zero_after_the_table(tmp_path):
    t = np.linspace(0.0, 1.0, 1001)
    w, wd, _ = _prof(tmp_path)(t, 10.0, 0.0, 2.0)
    assert np.all(w[t > 0.5001] == 0.0) and wd.min() < -500.0


def test_unknown_word_is_refused(tmp_path):
    with pytest.raises(ValueError, match="after last"):
        _prof(tmp_path, "after last\n")
