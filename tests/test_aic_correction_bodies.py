"""aic_correction with bodies: the wing boxes of the wing-body models reproduce a target loading (consistency checks)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero import aic_correction as AC
from flaap.aero import zona6 as z6
from flaap.aero.gaf import AeroModel, rigid_aero_modes
from flaap.aero.slender_body import SlenderZona6Model
from flaap.aero.sonic_panel import sonic_mesh
from flaap.aero.supersonic_body import SupersonicBodyModel
from flaap.aero.supersonic_panel import panel_mesh
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import parse_txt, read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

KINDS = ("plunge", "pitch")
CASES = [("zona6", 0.6), ("slender", 0.6), ("zona7", 1.5)]


def _tank(xc=(0.0, 0.1, 0.3, 0.7, 0.9), r=(0.0, 0.05, 0.08, 0.08, 0.02), centre=(-0.2, 1.5, 0.0), half=False):
    st = np.c_[xc, r]
    x = np.unique(np.r_[np.linspace(0, st[-1, 0], 13), st[:, 0]])
    bp = z6.body_from_table("b", centre, "circle", np.c_[x, np.interp(x, st[:, 0], st[:, 1])], st[-1, 0], 0, 8, half)
    bp.symmetry = "symmetric"
    return bp


def _model(kind, M, r=0.13):
    """Rectangular wing with a tip tank: with radius 0.13 the outboard boxes lie inside the tank, with 0.08 none."""
    m = build_mesh([Surface("w", (0, 0, 0), 0.5, (0, 1.5, 0), 0.5, nchord=4, nspan=8)], "symmetric")
    if kind == "zona7":
        m = panel_mesh(m, "auto", mach=M)
    bp = _tank(r=(0.0, 0.7 * r, r, r, 0.3 * r))
    modes, bm = rigid_aero_modes(m, 0.0, KINDS), z6.rigid_body_modes(bp, 0.0, KINDS)
    if kind == "zona7":
        return SupersonicBodyModel(m, modes, bp, bm, M, 0.25, n_circ=8, interior=z6.inside_body(m.colloc, bp))
    cls = z6.Zona6Model if kind == "zona6" else SlenderZona6Model
    return cls(m, modes, bp, bm, M, 0.25, interior=z6.inside_body(m.colloc, bp))


def _wing_dcp(zm, k=0.0):
    return zm.solve(k, gust=False)[2][:, 1]                    # pitch column


def _strip_target(zm, scale, dx=0.0):
    geo = AC.strip_geometry(zm.mesh)
    cl, xcp, _ = AC.strip_coefficients(zm.mesh, np.real(zm.pitch_pressure(0.0)), geo)
    return AC.CorrectionTarget(zm.mach, coord="eta", surface=np.asarray(geo["surface"]), pos=geo["eta"],
                               cl_alpha=scale * cl, x_cp=xcp + dx), geo


@pytest.mark.parametrize("kind,M", CASES)
def test_wing_operator_and_pitch_pressure(kind, M):
    """The eliminated system gives the pressures of the full one; the unit pitch is the pitch mode of the model."""
    zm = _model(kind, M)
    for k in (0.0, 0.3):
        p = zm.pitch_pressure(k, 0.0)
        assert np.allclose(p, _wing_dcp(zm, k), rtol=1e-9, atol=1e-9 * np.abs(p).max())
        q0, g0 = zm.solve(k)[:2]
        zm.correction = AC.AICCorrection("pressure", np.ones(zm.mesh.n))
        q1, g1 = zm.solve(k)[:2]
        zm.correction = None
        assert np.allclose(q0, q1, rtol=1e-7, atol=1e-7 * np.abs(q0).max())
        assert np.allclose(g0, g1, rtol=1e-7, atol=1e-7 * np.abs(g0).max())


@pytest.mark.parametrize("method", AC.METHODS)
@pytest.mark.parametrize("kind,M", CASES)
def test_strip_target_is_reproduced(kind, M, method):
    zm = _model(kind, M, 0.25 if kind == "zona7" else 0.13)  # M >= 1: only a strip wholly inside the tank is left out
    target, geo = _strip_target(zm, 0.9, 0.01)
    inside = np.asarray(zm.interior, bool)
    zm.correction = AC.compute_correction(zm.mesh, np.real(zm.wing_operator(0.0)), target, method, inside=inside,
                                          pressure=zm.pitch_pressure(0.0))
    cl, xcp, _ = AC.strip_coefficients(zm.mesh, np.real(_wing_dcp(zm)), geo)
    cut = np.array([inside[i].any() for i in geo["boxes"]])
    assert cut.any() and not cut.all()
    assert np.all(zm.correction.factors[np.concatenate([geo["boxes"][j] for j in np.flatnonzero(cut)])] == 1.0)
    assert zm.correction.n_limited == 0
    assert np.allclose(cl[~cut], target.cl_alpha[~cut], rtol=1e-6)
    assert np.allclose(xcp[~cut], target.x_cp[~cut], atol=1e-6)
    s = zm.correction.report["summary"]
    assert s["CLalpha_corrected"] == pytest.approx(0.9 * s["CLalpha_dlm"], rel=1e-6)


@pytest.mark.parametrize("kind,M", CASES)
def test_body_load_follows_the_corrected_wing(kind, M):
    """Wing pressures times 0.8 at every k; the body load is linear in the wing pressure, so it moves by 0.2 of the
    part that the wing induces."""
    zm = _model(kind, M, r=0.08)
    assert not zm.interior.any()                              # every box corrected
    n = zm.mesh.n
    q, qh = [], []
    for f in (1.0, 0.8, 0.6):
        zm.correction = AC.AICCorrection("pressure", np.full(n, f))
        r = zm.solve(0.2, gust=False)
        q.append(np.asarray(r[0]))
        qh.append(np.asarray(r[2]))
    assert np.allclose(qh[1], 0.8 * qh[0], rtol=1e-8, atol=1e-10)
    assert np.allclose(q[1], 0.5 * (q[0] + q[2]), rtol=1e-7, atol=1e-7 * np.abs(q[0]).max())


def test_box_target_and_unsteady_target():
    zm = _model("zona6", 0.6)
    inside = np.asarray(zm.interior, bool)
    geo = AC.strip_geometry(zm.mesh)
    cut = AC._strips_inside(zm.mesh, geo, inside)
    want = np.real(zm.pitch_pressure(0.0)) * np.where(cut, 1.0, 0.85)
    zm.correction = AC.compute_correction(zm.mesh, np.real(zm.wing_operator(0.0)),
                                          AC.CorrectionTarget(0.6, box_dcp=want), "pressure", inside=inside,
                                          pressure=zm.pitch_pressure(0.0))
    assert np.allclose(np.real(_wing_dcp(zm))[~cut], want[~cut], rtol=1e-9)
    zm.correction = None
    ks = np.array([0.0, 0.4])
    fac = np.array([0.9, 0.9 * np.exp(-0.1j)])
    tg = np.array([fac[i] * zm.pitch_pressure(k, 0.1) for i, k in enumerate(ks)])
    zm.correction = AC.compute_unsteady_correction(zm.mesh, zm.wing_operator,
                                                   AC.UnsteadyTarget(0.6, ks, 0.1, box_dcp=tg), "pressure", 0.25,
                                                   pressure=zm.pitch_pressure, inside=inside)
    corr, zm.correction = zm.correction, None
    base = zm.solve(0.4, gust=False)[2]
    zm.correction = corr
    assert np.allclose(zm.solve(0.4, gust=False)[2][~cut], fac[1] * base[~cut], rtol=1e-6)


def test_far_body_gives_the_correction_of_the_wing_alone():
    """A tiny body far away: the same factors and the same corrected Q as the DLM correction."""
    m = build_mesh([Surface("w", (0, 0, 0), 0.5, (0.2, 1.5, 0), 0.4, nchord=4, nspan=6)], "symmetric")
    bp = _tank(r=(0.0, 1e-4, 1e-4, 1e-4, 0.0), centre=(0.0, 0.5, 40.0))
    modes = rigid_aero_modes(m, 0.0, KINDS)
    zm = z6.Zona6Model(m, modes, bp, z6.rigid_body_modes(bp, 0.0, KINDS), 0.5, 0.25)
    am = AeroModel(m, modes, 0.5, 0.25)
    target = _strip_target(zm, 0.9, -0.01)[0]
    a = AC.compute_correction(m, np.real(am.aic(0.0)), target)
    b = AC.compute_correction(m, np.real(zm.wing_operator(0.0)), target, pressure=zm.pitch_pressure(0.0),
                              inside=zm.interior)
    assert np.allclose(a.factors, b.factors, atol=1e-4)


# ---------------------------------------------------------------------------------- launcher
ROOT = Path(__file__).parents[1]
WING = f"""model flutter
mode pk
structure nastran
structure_file {(ROOT / "configs/flutter/ex36/wing_tiptank.bdf").as_posix()}
units si
symmetry symmetric
surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 4, 16
bref 0.25
nmodes 3
plots false
k_list 0.001, 0.05, 0.2, 0.6, 1.2
"""
BODY = "body1 tiptank, -0.2, 1.5, 0.0, 0.9, 0.06, ellipsoid, nearest\nbody_n_axial 12\nbody_n_circ 8\n"


def _target_file(tmp_path, mach, cl=3.0, xcp=0.3):
    f = tmp_path / f"target_{mach}.txt"
    f.write_text(f"kind aic_correction_target\ntable strips\nmach surface eta cl_alpha x_cp\n{mach} 0 0.0 {cl} {xcp}\n"
                 f"{mach} 0 1.0 {0.7 * cl} {xcp}\nend\n")
    return f.as_posix()


@pytest.mark.parametrize("mach,method,extra,cl,xcp", [
    (0.5, "auto", "", 4.0, 0.27), (0.5, "zona6", "body_method slender\n", 4.0, 0.27), (1.5, "auto", "", 3.0, 0.45)])
def test_launcher_run(tmp_path, mach, method, extra, cl, xcp):
    tgt = _target_file(tmp_path, mach, cl, xcp)
    vel = "density 1.225\nvelocities 5, 90, 35\n" if mach < 1 else "density 0.0184\nvelocities 50, 700, 131\n"
    vf = {}
    for name, corr in (("base", ""), ("corr", f"aic_correction pressure\naic_correction_file {tgt}\n")):
        cfg = tmp_path / f"{name}.txt"
        cfg.write_text(WING + BODY + vel + f"mach {mach}\naero_method {method}\n{extra}{corr}"
                       f"output_dir {(tmp_path / name).as_posix()}\n")
        run_config(str(cfg), verbose=False)
        vf[name] = read_result(tmp_path / name / "results.txt")["summary"]["flutter_pk_boundary"]["V_tas"]
    assert vf["corr"] != pytest.approx(vf["base"], rel=1e-3)
    tabs = parse_txt((tmp_path / "corr/aic_correction.txt").read_text(encoding="utf-8"))["tables"]
    strips = next(t for n, t in tabs.items() if "strip" in n)
    c = {n: i for i, n in enumerate(strips["columns"])}
    rows = [r for r in strips["rows"] if r[c["cl_target"]] is not None]
    assert len(rows) == 16 if mach > 1 else 12 <= len(rows) < 16   # a strip inside the tank has no target
    for r in rows:
        assert float(r[c["cl_corrected"]]) == pytest.approx(float(r[c["cl_target"]]), rel=1e-4)


def _codes(text):
    return {d.code for d in resolve(parse_text(text))[1].diagnostics if d.severity.name == "ERROR"}


def test_rules(tmp_path):
    f = f"aic_correction pressure\naic_correction_file {_target_file(tmp_path, 0.5)}\n"
    vel = "density 1.225\nvelocities 5, 90, 35\nmach 0.5\n"
    assert "CFG-AERODB-011" not in _codes(WING + BODY + vel + f)
    assert "CFG-AERODB-011" in _codes(WING + BODY + vel + "aic_correction pressure\naic_correction_source tsd\n")
