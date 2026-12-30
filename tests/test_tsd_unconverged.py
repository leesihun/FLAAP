"""What a transonic mean flow that does not converge tells the user, and the second try of the correction factors."""
from pathlib import Path

import pytest

from flaap.aero import aic_correction
from flaap.aero.tsd import TSDSolver, parabolic_arc
from flaap.errors import UnconvergedFlow
from flaap.geometry import Surface
from flaap.launcher.diagnostics import from_exception
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

WING = Surface("w", (0, 0, 0), 1.0, (0, 1.5, 0), 1.0, nchord=6, nspan=6)


def _failed(mach, **kw):
    s = TSDSolver(WING, mach, parabolic_arc(0.05), nchord=12, nspan=6, **kw)
    s.steady(maxiter=1, ptc=False)
    with pytest.raises(RuntimeError) as e:
        s.require_converged_mean_flow()
    return from_exception(e.value)


def test_message_names_the_setting_that_helps():
    rec = _failed(0.97)
    assert rec["field"] == "tsd_flux_scheme" and rec["hint"] == "tsd_flux_scheme eo"
    assert _failed(0.97, flux_scheme="eo")["field"] == "tsd_maxiter"
    assert "tsd_flux_scheme" not in _failed(0.80)["message"]


def test_correction_factors_try_the_other_flux(monkeypatch):
    keep, lines = TSDSolver.require_converged_mean_flow, []

    def check(self):
        if self.flux_scheme == "murman":
            raise UnconvergedFlow("no")
        return keep(self)
    monkeypatch.setattr(TSDSolver, "require_converged_mean_flow", check)
    t = aic_correction.tsd_strip_target(WING, 0.80, 0.5, parabolic_arc(0.05), {"nchord": 12, "nspan": 6}, log=lines.append)
    assert len(t.cl_alpha) == 6 and any("Engquist-Osher" in x for x in lines)
    with pytest.raises(UnconvergedFlow) as e:
        aic_correction.tsd_strip_target(WING, 0.80, 0.5, parabolic_arc(0.05), {"nchord": 12, "nspan": 6},
                                        steady={"maxiter": 1, "ptc": False}, log=lines.append)
    assert e.value.field_name == "aic_correction_tsd_grid"


def test_notice_before_the_run_close_to_mach_one():
    def hints(mach, tip, *lines):
        text = ["model tsd", "mode steady", f"mach {mach}", "tsd_thickness naca0006", f"surface1 wing 0 0 0 1 {tip} 1.5 0 1 8 8", *lines]
        _, rep = resolve(parse_text("\n".join(text), Path("x.txt").resolve()))
        return [d.hint for d in rep.diagnostics if d.code == "CFG-TSD-023"]
    assert hints(0.97, 0) == ["tsd_flux_scheme eo"]
    assert hints(0.95, 0) == hints(0.97, 1.5) == hints(0.97, 0, "tsd_flux_scheme eo") == []
