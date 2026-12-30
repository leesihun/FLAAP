"""Consistency check of the FE / mass model of make_rocket_decks.py against the report's own analysis (NACA TN 3311
p.7-11): Theodorsen strip theory (incompressible, strips from tip to tip including the body intercept, no finite-span
correction) on the same FE modes, flutter by FLAAP's PK solver (flaap.flutter.pk_method).  The aerodynamics here is NOT
the one of the shipped configs (DLM); this isolates the structural/mass model from the aerodynamic model.

    python -I strip_theory_check.py            (from this folder; needs rocket_*_free_cal.bdf next to it)
Prints the strip-theory body-freedom flutter speed [ft/s] and frequency [cps] of vehicles D and E.  All three rigid
modes (surge, plunge, pitch of the half model) are kept: they are arbitrary combinations of the degenerate rigid space."""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
import numpy as np
from flaap.io.nastran_fe import build_nastran_fe
from flaap.aero.strip import strip_gaf_table
from flaap import flutter as F
FT = 0.3048; SLUG = 14.5939029


def strip_flutter(deck, sel, rho_slug, b_ft, xea_frac, vmax_fps=1500):
    fe = build_nastran_fe(os.path.join(HERE, deck))
    mm = fe.modes(10)
    nodes = mm.nodes; sh = mm.shapes; ids = fe.node_ids
    i14 = list(ids).index(14) if 14 in ids else None          # axis node at the elastic axis (body intercept)
    order = sorted([i14] + [i for i in range(len(ids)) if ids[i] > 100], key=lambda i: nodes[i, 1])
    y = nodes[order, 1]
    w = sh[order, 2, :][:, sel]; th = sh[order, 4, :][:, sel]
    c = 2 * b_ft * FT; b = c / 2
    ks = [0.0, 0.002, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.06, 0.1, 0.2, 0.4, 0.8, 1.2, 2.0]
    tab = strip_gaf_table(y, w, th, c, xea_frac, ks, mach=0.0, names=[f"m{i}" for i in sel], nstrip=300, bref=b, y_tip=y[-1])
    om = mm.omega[sel]
    res = F.pk_method(np.eye(len(sel)), np.diag(om ** 2), tab, rho_slug * SLUG / FT ** 3, np.linspace(20, vmax_fps * FT, 301))
    pts = [(round(p.velocity / FT, 1), round(p.freq_hz, 2)) for p in F.identify(res) if p.kind == "flutter"]
    return pts, om / 2 / math.pi


if __name__ == "__main__":
    # modes: 0..2 rigid (surge/plunge/pitch), 3 first bending, 4 second bending, 5 first torsion
    for deck, rho, b_ft, xea, ref in (("rocket_D_free_cal.bdf", 0.002272, 0.419, 0.3435, "report Table II strip theory 520 ft/s, 6.0 cps"),
                                      ("rocket_E_free_cal.bdf", 0.002260, 0.417, 0.37125, "report strip theory 435 ft/s, 4.3 cps")):
        pts, f = strip_flutter(deck, [0, 1, 2, 3, 5], rho, b_ft, xea)
        print(deck, "in-vacuo f [Hz]", np.round(f, 2), "| strip-theory flutter (ft/s, cps):", pts, "|", ref)
