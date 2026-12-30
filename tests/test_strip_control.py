"""Control surfaces of strip theory: Theodorsen's flap terms (flaap.aero.strip) and the control strips of a Nastran
CAERO4 / PAERO4 deck.  Reference of the deck: MSC Nastran example HA145D (Aeroelastic Analysis User's Guide
2023.1, PDF p.471 and 480-482, the PK flutter summary): configs/flutter/ex51/ha145d.bdf."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModel, AeroModes, control_aero_mode, rigid_aero_modes
from flaap.aero.strip import _flap_loads, _section_loads, mesh_strips, strip_mesh_table, theodorsen
from flaap.geometry import Surface, build_mesh
from flaap.io.nastran_aero import read_aero_deck
from flaap.io.results_txt import read_result
from flaap.launcher import parse_text, resolve, run_config

DECK = Path(__file__).resolve().parents[1] / "configs" / "flutter" / "ex51" / "ha145d.bdf"
FT = 0.3048


def _series(k, b, c, W, T, D, nmax=6000):
    """Lift, moment about mid-chord and hinge moment from the unsteady thin-aerofoil series (x = -cos t from mid-chord
    in semichords): incidence f = P0 + 2 sum P_n cos n t, dcp = 4 [a0 cot(t/2) + 2 sum a_n sin n t]."""
    n = np.arange(0, nmax + 2)
    ph = np.arccos(-c)
    # rigid chord h = W - T b x: f = T - ik (W/b - T x)
    P = np.zeros(nmax + 2, complex)
    P[0] = T - 1j * k * W / b
    P[1] = -0.5j * k * T                                    # x = -cos t
    # flap h = -b (x - c) D aft of the hinge: f = D (1 + ik (x - c))
    m = n[1:].astype(float)
    s = lambda q: np.where(q == 0, np.pi - ph, (np.sin(q * np.pi) - np.sin(q * ph)) / np.where(q == 0, 1.0, q))  # noqa: E731
    I0 = np.concatenate([[np.pi - ph], -np.sin(m * ph) / m])
    I1 = 0.5 * (s(n - 1.0) + s(n + 1.0))                     # int cos t cos n t
    P += D / np.pi * ((1 - 1j * k * c) * I0 - 1j * k * I1)
    a0 = theodorsen(k) * (P[0] - P[1]) + P[1]
    q = np.arange(1, nmax + 1)
    a = 1j * k / (2 * q) * (P[q - 1] - P[q + 1]) - P[q]
    L = 4 * np.pi * b * (a0 + a[0])
    M = 2 * np.pi * b ** 2 * (a0 + a[1])
    # hinge moment, trailing edge down: -b^2 int dcp (x - c) sin t dt over the flap
    x, w = np.polynomial.legendre.leggauss(400)
    t = ph + 0.5 * (np.pi - ph) * (x + 1)
    w = 0.5 * (np.pi - ph) * w
    H = -b ** 2 * 4 * a0 * np.sum(w * (1 + np.cos(t)) * (-np.cos(t) - c))
    # int sin n t sin t (-cos t - c) = -1/2 int sin n t sin 2t - c int sin n t sin t
    ss = lambda p: 0.5 * (s(q - p) - s(q + p))               # noqa: E731
    H += -b ** 2 * 8 * np.sum(a * (-0.5 * ss(2.0) - c * ss(1.0)))
    return L, M, H


@pytest.mark.parametrize("k", [0.0, 0.05, 0.4, 1.5])
@pytest.mark.parametrize("c", [-0.2, 0.5, 0.8])
def test_flap_terms_agree_with_the_thin_aerofoil_series(k, c):
    b = 1.7
    for W, T, D in ((1.0, 0, 0), (0, 1.0, 0), (0, 0, 1.0)):
        one = lambda v: np.array([[complex(v)]])             # noqa: E731
        C = theodorsen(np.array([k]))
        L, M = _section_loads(np.array([k]), np.array([b]), np.zeros(1), one(W), one(T), C)
        Lf, Mf, H = _flap_loads(np.array([k]), np.array([b]), np.array([c]), one(W), one(T), one(D), C)
        got = [complex((L + Lf)[0, 0]), complex((M + Mf)[0, 0]), complex(H[0, 0])]
        for g, r in zip(got, _series(k, b, c, W, T, D)):
            assert abs(g - r) < 2e-6 * b ** 2


def _wing(span, nchord=8, nspan=24):
    mesh = build_mesh([Surface("w", (0.0, 0.0, 0.0), 1.0, (0.0, span, 0.0), 1.0, nchord=nchord, nspan=nspan)],
                      "symmetric")
    on = mesh.colloc[:, 0] > 0.75
    mesh.control = {"flap": np.where(on, 0.75, np.nan)}
    return mesh


def test_gafs_with_a_flap_agree_with_the_dlm_on_a_slender_wing():
    """Loads per span at the middle of a wing of aspect ratio 40 (heave, pitch, flap): strips against doublet-lattice
    boxes of about unit aspect ratio.  What is left is the finite span at low k (phase of the circulation) and the
    chordwise box count at the hinge."""
    span, ns = 20.0, 60
    mesh = _wing(span, 16, ns)
    modes = rigid_aero_modes(mesh, 0.5, ("plunge", "pitch")) + control_aero_mode(mesh, "flap")
    middle = (mesh.colloc[:, 1] < span / ns)[:, None]
    probe = AeroModes(0.0 * modes.h_c, 0.0 * modes.hx_c, modes.h_f * middle, ["l", "m", "h"])
    kv = np.array([0.05, 0.3])
    s = strip_mesh_table(mesh, modes, 0.0, 0.5, kv, gust=False).Q / span
    d = AeroModel(mesh, modes + probe, 0.0, 0.5).table(kv, gust=False).Q[:, 3:, :3] * ns / span
    err = np.abs(s - d)
    assert (err[:, 0] < [0.035, 0.08, 0.105]).all()        # lift: of about 2.5, 5.7, 3.5
    assert (err[:, 1] < [0.012, 0.025, 0.03]).all()        # moment about the middle of the chord: 0.6, 1.4, 0.25
    assert (err[:, 2] < [0.002, 0.003, 0.006]).all()       # hinge moment: 0.016, 0.037, 0.057


def test_mesh_strips_give_the_control_rotation():
    mesh = _wing(6.0)
    modes = rigid_aero_modes(mesh, 0.5, ("pitch",)) + control_aero_mode(mesh, "flap")
    st = mesh_strips(mesh, modes)
    assert np.allclose(st["x_hinge"], 0.75)
    assert np.allclose(st["D"], [[0.0, 1.0]]) and np.allclose(st["T"], [[1.0, 0.0]])
    assert np.allclose(st["W"], 0.0) and st["bend"].max() < 1e-9
    mesh.control = {"all": np.zeros(mesh.n)}
    st = mesh_strips(mesh, modes)                     # an all-movable surface: a rigid chord, no hinge on the strip
    assert np.all(np.isnan(st["x_hinge"])) and np.allclose(st["D"], 0.0)


def test_ha145d_aileron_on_caero4_strips(tmp_path):
    """MSC Nastran HA145D: flutter 1133 ft/s, divergence 1419.9 ft/s, aileron 59.993 Hz, and the roots 1 - 3 at
    1000 ft/s and 1200 ft/s of the flutter summary (without the aileron angle the flutter speed is 1163 ft/s)."""
    p = tmp_path / "c.txt"
    p.write_text(f"model flutter\nmode pk\nstructure nastran\nstructure_file {DECK}\nunits in_lbf_s\naero_deck {DECK}\n"
                 "aero_method strip\nnmodes 11\nmach 0.0\ndensity 1.22557\ndamping 0.0\nplots false\n"
                 "k_list 0.001, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.20, 0.50, 1.0, 1.5\n"
                 f"velocities 243.84, 487.68, 41\noutput_dir {tmp_path / 'o'}\n", encoding="utf-8")
    run_config(p, verbose=False)
    s = read_result(tmp_path / "o" / "results.txt")["summary"]
    assert s["strip_count"] == 9 and s["strip_control_strips"] == 3
    assert abs(s["frequencies_hz"][10] / 59.99286 - 1) < 1e-4
    assert abs(s["flutter_pk_boundary"]["V_tas"] / FT / 1133.0 - 1) < 0.005
    assert abs(s["V_divergence"] / FT / 1419.9 - 1) < 0.001
    r = read_result(tmp_path / "o" / "flutter_pk.txt")
    V, f, g = (np.asarray(r[k], float) for k in ("V", "freq", "g"))
    for v, j, fr, gr in ((1000.0, 1, 3.0969679, -0.025869235), (1000.0, 2, 7.3228993, -0.16996393),
                         (1200.0, 1, 2.9918036, 0.012074869), (1200.0, 2, 7.3217797, -0.23574747)):
        assert abs(np.interp(v * FT, V[:, j], f[:, j]) - fr) < 1e-3
        assert abs(np.interp(v * FT, V[:, j], g[:, j]) - gr) < 4e-4


def _deck(tmp_path, *changes):
    t = DECK.read_text(encoding="utf-8")
    for old, new in changes:
        assert t.count(old) >= 1, old
        t = t.replace(old, new)
    p = tmp_path / "d.bdf"
    p.write_text(t, encoding="utf-8")
    return read_aero_deck(str(p), strip=True)


def test_control_strips_hinge_factors_and_lift_slopes_of_the_deck(tmp_path):
    a = _deck(tmp_path)
    g, = a.strips
    assert a.unsupported == {} or not a.unsupported
    assert g["flap"] == {1006: [6], 1007: [8], 1008: [10]} and g["nbox"] == 12
    assert np.allclose(g["weights"][5:8, 2], 0.5) and np.allclose(g["weights"][:, :2], 1.0)
    mesh = build_mesh(a.surfaces)
    le, te = mesh.corners[5, 0, 0], mesh.corners[6, 3, 0]
    assert np.isclose((mesh.corners[6, 0, 0] - le) / (te - le), 0.75)
    # LCLA: a Mach number and nine lift slopes; CLA -1 scales them by Prandtl-Glauert, CLA 1 takes them per Mach number
    sl = "\n".join("".join(f"{x:<8}" for x in r).rstrip() for r in
                   (["AEFACT", 7, "0.5"] + ["5.0"] * 6 + ["+LS"], ["+LS"] + ["4.0"] * 3))
    a = _deck(tmp_path, ("PAERO4  1001    0       0  ", "PAERO4  1001    -1      7  "), ("\nENDDATA", f"\n{sl}\nENDDATA"))
    kind, ((m, v),) = a.strips[0]["lift_slope_factor"]
    assert kind == "pg" and m == 0.5 and np.allclose(v, np.r_[[5.0] * 6, [4.0] * 3] / (2 * np.pi))


def test_open_gap_and_aerodynamic_balance_are_reported(tmp_path):
    line = "+PA43   0.25    0.0     0.50    0.25    0.0     0.0     0.0     0.0"
    u = _deck(tmp_path, (line, line.replace("0.25    0.0     0.50", "0.25    0.01    0.40"))).unsupported
    assert any("GAPOC 0.01" in k for k in u) and any("DOC 0.4" in k for k in u)


def test_strip_controls_in_the_preflight():
    base = ("model flutter\nmode pk\nstructure goland\naero_method strip\nhinge_dof a\nhinge_frequency 6\n"
            "control_mass 3.7\ncontrol1 a, goland, {}, 0.5, 0.8\n")
    codes = lambda h: [d.code for d in resolve(parse_text(base.format(h)))[1].diagnostics  # noqa: E731
                       if d.severity == "error"]
    assert codes(0.75) == [] and codes(0.0) == []           # hinge 0: the surface moves as a whole
