"""Net root bending moment in gusts and turbulence against flight tests and calculations.

Sources (public NACA reports, not in the repository; curves read from the figures):
  R1181  J. C. Houbolt, E. E. Kordes, "Structural Response to Discrete and Continuous Gusts of an Airplane
         Having Wind-Bending Flexibility and a Correlation of Calculated and Flight Results", NACA Report 1181 (1954):
         table 4 (p. 16) airplanes A, B, C; fig. 12 (p. 16) transfer functions; fig. 13 (p. 17) strain amplification
         in rough air, flight and theory
  TN2897 the same authors, NACA TN 2897 (1953): fig. 1 masses (pp. 19-20), fig. 2 chords and fig. 3 bending inertia
         (p. 21), fig. 4 root bending moment against gust length (p. 22; its airplane A is airplane B of R1181)

The wings are unswept, bend only, and the aircraft plunges: a half beam with T3 and R1 at every grid.
"""
from __future__ import annotations

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result

LB, FT, IN, MPH = 0.45359237, 0.3048, 0.0254, 0.44704
RHO = 0.00238 * 515.378818          # table 4, slugs/cu ft

# semi: half span [in]; chord: stations of the half span, ft; inertia: stations, in^4; struct: outline of the structural
# weight, lb; blocks: fuel and engines (from, to, height, height, lb); fus: (station, lb); w1: rad/s; st: load station [in];
# flight, theory: fig. 13; E [Pa] sets w1 (the reports give no modulus)
PLANES = {
    "A": dict(semi=570, chord=([0, .24, 1], [14.17, 14.17, 4.15]),
              inertia=([0, .12, .2, .3, .4, .5, .6, .7, .8, 1], [2900, 2900, 2650, 2000, 1150, 650, 430, 300, 230, 215]),
              struct=([0, .213, .2131, .25, .2501, 1], [68, 68, 51, 51, 26, 6], 2060),
              blocks=[(.012, .127, 140, 122, 1200), (.135, .213, 1, 1, 2970)], fus=(.051, 5770),
              w1=27.4, mph=185, st=50, E=7.57e10, flight=1.05, theory=1.03),
    "B": dict(semi=560, chord=([0, 1], [13.65, 5.0]),
              inertia=([0, .05, .1, .15, .2, .25, .3, .35, .4, .5, .6, .7, .8, .9, 1],
                       [2600, 2740, 2800, 2720, 2480, 2150, 1800, 1540, 1310, 900, 580, 330, 230, 220, 215]),
              struct=([0, .30, 1.0], [70, 92, 12], 2380),
              blocks=[(.215, .30, 1, 1, 4960), (.312, .60, 236, 92, 1245)], fus=(.09, 8150),
              w1=21.4, mph=255, st=56, E=7.35e10, flight=1.205, theory=1.165),
    "C": dict(semi=850, chord=([0, 1], [17.08, 7.5]),
              inertia=([0, .05, .1, .15, .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .75, .8, .85, .9, 1],
                       [25500, 23500, 20900, 18100, 15800, 13900, 12100, 10300, 8600, 7000, 5500, 4200, 3000, 2000, 1250,
                        750, 450, 300, 230, 215]),
              struct=([0, .10, .27, .50, .67, 1], [98, 157, 157, 94, 30, 4], 9350),
              blocks=[(.067, .15, 225, 229, 5076), (.15, .253, 1, 1, 9988), (.253, .40, 208, 207, 6650),
                      (.40, .50, 1, 1, 9950), (.50, .60, 175, 157, 2725)], fus=(.06, 9210),
              w1=15.6, mph=250, st=60, E=5.90e10, flight=1.31, theory=1.305),
}


def _masses(p, n):
    """Half-aircraft weight [kg] at the n + 1 grids."""
    y = np.linspace(0, 1, n * 40 + 1)
    ym = 0.5 * (y[1:] + y[:-1])
    d = np.interp(ym, *p["struct"][:2])
    d *= p["struct"][2] / d.sum()
    for a, b, h0, h1, w in p["blocks"]:
        f = np.interp(ym, (a, b), (h0, h1)) * ((ym > a) & (ym < b))
        d += w * f / f.sum()
    x, w = np.r_[ym * n, p["fus"][0] * n], np.r_[d, p["fus"][1]]
    i = x.astype(int)
    node = np.zeros(n + 1)
    np.add.at(node, i, w * (1 - (x - i)))
    np.add.at(node, i + 1, w * (x - i))
    return node * LB


def _deck(p, stiff, n=40):
    m, L = _masses(p, n), p["semi"] * IN
    o = ["SOL 103", "CEND", "BEGIN BULK", f"MAT1,1,{p['E'] * stiff:.4e},,0.33,0.0"]
    for i in range(n + 1):
        o += [f"GRID,{i + 1},,1.6,{L * i / n:.6f},0.0,,{'12456' if i == 0 else '1256'}", f"CONM2,{1000 + i},{i + 1},,{m[i]:.6f}"]
    for i in range(n):
        I = np.interp((i + 0.5) / n, *p["inertia"]) * IN ** 4
        o += [f"PBAR,{i + 1},1,1.0,{I:.6e},{I:.6e},{I:.6e}", f"CBAR,{i + 1},{i + 1},{i + 1},{i + 2},0.0,0.0,1.0"]
    return "\n".join(o + ["ENDDATA", ""])


def _run(d, name, rigid, mode_keys):
    """Gust run; the rigid aircraft is the same wing a hundred times stiffer."""
    p = PLANES[name]
    d.mkdir(parents=True, exist_ok=True)
    (d / "wing.bdf").write_text(_deck(p, 100.0 if rigid else 1.0))
    y, c, L = *p["chord"], p["semi"] * IN
    surf = "\n".join(f"surface{i + 1} wing{i + 1}, 0, {L * y[i]:.5f}, 0, {c[i] * FT:.5f}, 0, {L * y[i + 1]:.5f}, 0, "
                     f"{c[i + 1] * FT:.5f}, 6, {round(20 * (y[i + 1] - y[i]))}" for i in range(len(y) - 1))
    (d / "c.txt").write_text(f"""model gust
structure nastran
structure_file wing.bdf
symmetry symmetric
rigid_modes true
rigid_body_axes plunge
nmodes {1 if rigid else 4}
{surf}
station1 root, 0, {p['st'] * IN:.5f}, 0, 0, 1, 0
velocity {p['mph'] * MPH}
density {RHO}
mach 0.0
loads_output true
plots false
{mode_keys}
""")
    launcher.run_config(str(d / "c.txt"), output_dir=str(d / "out"), verbose=False)
    r = read_result(str(d / "out" / "results.txt"))
    assert r["status"] == "ok", r.get("error")
    return d / "out"


def _turbulence(d, name, rigid, extra=""):
    """(sigma, N0, |H|^2 of the root moment as function of the wave number [rad/ft]) of the net root bending moment."""
    p = PLANES[name]
    V = p["mph"] * MPH
    top = 0.1 / FT * V / (2 * np.pi)              # fig. 12 ends at 0.1 rad/ft
    out = _run(d, name, rigid, f"""mode continuous
gust_psd dryden
turbulence_length {1000 * FT}
turbulence_intensity {FT}
turbulence_method direct
turbulence_frequencies 0.002, {top:.6f}, 1200
span_stations 0
{extra}""")
    s = next(r for r in read_result(str(out / "loads_turbulence.txt"))["stats"]
             if (r["station"], r["component"], r["method"]) == ("root", "Mx", "fsm"))
    return s["A_bar"], s["N0"], out


@pytest.fixture(scope="module")
def rough_air(tmp_path_factory):
    d = tmp_path_factory.mktemp("rough_air")
    return {n: {k: _turbulence(d / f"{n}_{k}", n, k == "rigid") for k in ("flexible", "rigid")} for n in PLANES}


def test_first_bending_frequency_of_the_flight_tested_wings(rough_air):
    for n, p in PLANES.items():
        f = read_result(str(rough_air[n]["flexible"][2] / "results.txt"))["summary"]["frequencies_hz"]
        assert min(x for x in f if x > 0.5) == pytest.approx(p["w1"] / 2 / np.pi, rel=0.01)


def test_strain_amplification_in_rough_air_against_flight(rough_air):
    """Fig. 13: flexible / rigid root bending at the same number of peaks per second.  The report takes the stress level
    "equal to twice the mean-square stress"; read here as two times the rms stress: 1.13 / 1.20 / 1.35 against 1.05 / 1.205 /
    1.31 in flight.  (s^2 = 2 sigma^2 gives 1.22 / 1.32 / 1.62, and the ratio of the rms values is 1.05 / 1.11 / 1.18.)  The
    spectrum of the flights is known as a figure only (NACA TN 2853 fig. 2); Dryden with L = 1000 ft is within 1 % of it here."""
    amp = {}
    for n in PLANES:
        amp[n] = _amplification(rough_air[n]["flexible"], rough_air[n]["rigid"])
    for n, p in PLANES.items():
        assert amp[n] == pytest.approx(p["flight"], rel=0.10)
    assert amp["A"] < amp["B"] < amp["C"]


def _amplification(flexible, rigid):
    (sf, nf, _), (sr, nr, _) = flexible, rigid
    return 2 * sf / sr / np.sqrt(4 + 2 * np.log(nr / nf))


@pytest.mark.parametrize("name", list(PLANES))
def test_strain_amplification_with_strip_theory(tmp_path, name):
    """aero_method strip, the theory of the report: 1.08 / 1.13 / 1.25 against 1.05 / 1.205 / 1.31 in flight and 1.03 /
    1.165 / 1.305 calculated there."""
    amp = _amplification(*(_turbulence(tmp_path / k, name, k == "rigid", "aero_method strip") for k in ("flexible", "rigid")))
    assert amp == pytest.approx(PLANES[name]["flight"], rel=0.08)
    assert amp == pytest.approx(PLANES[name]["theory"], rel=0.08)


# half-sine gusts of H chords from the start to the peak: K_root = M / (pi rho V U M_c0), flexible and rigid (TN2897 fig. 4)
K_ROOT = {2: (0.46, 0.41), 4: (0.55, 0.455), 8: (0.46, 0.43)}


@pytest.mark.parametrize("method, tol", [("dlm", 0.13), ("strip", (0.20, 0.08, 0.08))])
@pytest.mark.parametrize("rigid", [False, True])
def test_root_moment_against_gust_length(tmp_path, rigid, method, tol):
    """The reference is two-dimensional strip theory with one bending mode; with the DLM the finite span lowers the rigid
    value of long gusts.  With aero_method strip the short gust gives more (0.481 rigid against 0.41): the report builds
    the lift up with one reference chord (164 in) at every section, FLAAP with the chord of the section, which is shorter
    outboard.  A separate step-response calculation (Wagner, Kussner; rigid, plunge) shows it: 0.39 / 0.43 / 0.42 with one
    chord, 0.46 / 0.49 / 0.46 with the local chords."""
    c0 = 164 * IN
    V = PLANES["B"]["mph"] * MPH
    out = _run(tmp_path, "B", rigid, f"""mode discrete
gust_shape sine
gust_ncycles 0.5
gust_velocity 1.0
gust_refine 0
gust_gradients {4 * c0}, {16 * c0}, 3
nlag 6
aero_method {method}""")
    c = read_result(str(out / "curves_gust_envelope.txt"))["curves"]["root.Mx.fsm"]
    k = np.array(c["y"] if isinstance(c, dict) else c, float) / (np.pi * RHO * V * 6680 * FT ** 3)
    ref = np.array([v[rigid] for v in K_ROOT.values()])
    assert np.all(np.abs(k / ref - 1.0) <= tol), k
