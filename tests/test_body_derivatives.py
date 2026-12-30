"""Derivatives, CL_trim and rate derivatives of a wing-body model: the bodies are counted as in the GAFs."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher import trim_routes as T

ROOT = Path(__file__).resolve().parents[1]
CASE = (ROOT / "configs/trim/ex12/config_demo_wingbody_derivatives.txt").read_text(encoding="utf-8")


def run(tmp_path, name, **kw):
    lines = [x for x in CASE.splitlines() if x.split()[:1] and x.split()[0] not in (*kw, "output_dir")]
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text("\n".join(lines + [f"{k} {x}" for k, x in kw.items()]) + "\n", encoding="utf-8")
    return result(cfg, tmp_path / name)


def result(cfg, where):
    r = run_config(cfg, output_dir=where, verbose=False)
    assert r["status"] == "ok", r["error"]
    d = where / "derivatives.txt"
    return dict(r["summary"], derivatives=read_result(d)["derivatives"] if d.is_file() else None)


def value(s, var, coef, form="rigid"):
    t = s["derivatives"]
    return next(float(r[form]) for r in t if r["variable"] == var and r["coefficient"] == coef)


@pytest.fixture()
def seen(monkeypatch):
    got = {}
    org = T.gaf_table

    def keep(out, case, *a, **k):
        got["tab"], got["case"] = org(out, case, *a, **k), case
        return got["tab"]
    monkeypatch.setattr(T, "gaf_table", keep)
    return got


def test_rigid_derivatives_equal_the_generalized_forces(tmp_path, seen):
    """The plunge and pitch rows of Q(0) are the lift and the moment of the whole aircraft."""
    s = run(tmp_path, "d", dynamic_derivatives="true", dynamic_k="0.002")
    tab, case = seen["tab"], seen["case"]
    S, c, _, _ = T.reference_lengths(case.mesh, case.values, case)
    n, Q = list(tab.names), np.real(tab.Q[0])
    for var in ("alpha", "pitch_rate", "elevator"):
        assert value(s, var, "CL") == pytest.approx(Q[n.index("plunge"), n.index(var)] / S, rel=1e-9)
        assert value(s, var, "Cm") == pytest.approx(Q[n.index("pitch"), n.index(var)] / (S * c), rel=1e-9)
    dyn = s["derivatives_dynamic"]
    assert float(dyn["CL_q"]) == pytest.approx(value(s, "pitch_rate", "CL"), rel=0.02)
    assert float(dyn["Cm_q"]) == pytest.approx(value(s, "pitch_rate", "Cm"), rel=0.02)


def test_rate_derivatives_take_the_aic_correction(tmp_path):
    f = tmp_path / "target.txt"
    f.write_text("kind aic_correction_target\ntable strips\nmach surface eta cl_alpha x_cp\n"
                 + "".join(f"0.0 {s} {e} 3.0 0.3\n" for s in (0, 1) for e in (0.0, 1.0)) + "end\n")
    kw = dict(dynamic_derivatives="true", dynamic_k="0.002", mach="0.0")
    a = run(tmp_path, "a", **kw)
    b = run(tmp_path, "b", aic_correction="pressure", aic_correction_file=f.as_posix(), **kw)
    dyn = b["derivatives_dynamic"]
    assert abs(float(dyn["Cm_q"]) / float(a["derivatives_dynamic"]["Cm_q"]) - 1) > 0.05
    assert float(dyn["CL_q"]) == pytest.approx(value(b, "pitch_rate", "CL"), rel=0.02)
    assert float(dyn["Cm_q"]) == pytest.approx(value(b, "pitch_rate", "Cm"), rel=0.02)


def test_body_moves_the_neutral_point_forward(tmp_path):
    """Cm_alpha of the body alone (slender-body theory: 2 * volume / (S c) nose up, less for a finite body)."""
    with_body = run(tmp_path, "b")
    cfg = tmp_path / "w.txt"
    cfg.write_text("\n".join(x for x in CASE.splitlines() if not x.startswith(("body", "output_dir", "aero_method")))
                   + "\naero_method dlm\n", encoding="utf-8")
    wing = result(cfg, tmp_path / "w")
    dcm = value(with_body, "alpha", "Cm") - value(wing, "alpha", "Cm")
    assert dcm > 0.15


def test_trimmed_lift_carries_the_weight(tmp_path):
    s = run(tmp_path, "t", mode="static")
    q = 0.5 * 1.225 * 100.0 ** 2
    assert float(s["CL_trim"]) * q * float(s["s_ref"]) == pytest.approx(float(s["weight_N"]), rel=1e-3)
