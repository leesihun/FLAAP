"""BAH wing (MSC Nastran HA145C): exact Theodorsen strip theory, K-method flutter and divergence, with FLAAP's modes.

No FLAAP config key selects strip theory (flaap/aero/strip.py says "No launcher route uses this module"), so this is
a Python-API run, not a config run.  It uses only flaap code:
  * the case of config_ha145b_dlm_pk.txt (BAH structure of ha145b.bdf, 10 modes, spline of the deck) -> mode shapes
    on the DLM boxes (AeroModes.h_c, hx_c);
  * the six streamwise strips of AEFACT 77 are the six spanwise box rows of the DLM mesh (4 chordwise boxes each);
    for every strip the mode shape is reduced to the displacement w at the 35 % chord elastic axis and the nose-up
    twist theta = -hx (the beam spline of the deck is linear along the chord, so hx is constant over the chord);
    the root strip (boxes 1001-1004) is not attached, as in the deck (SPLINE2 on boxes 1005 - 1024, strip 4000 does
    not move in HA145C);
  * flaap.aero.strip.strip_gaf_table gives Q(k) of every strip (Theodorsen C(k), 2-D lift slope 2 pi, no compressibility
    correction: PAERO4 CLA = 0, CIRC = 0); the sum over the strips is the GAF table;
  * flaap.flutter.k_method / pk_method solve flutter, flaap.flutter.static_divergence the divergence.
Run:  python -X utf8 strip_theory_ha145c.py     -> ../output/ha145c_strip/strip_results.txt
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))

from flaap.margin import config_values                       # noqa: E402
from flaap.launcher.builder import build_case                # noqa: E402
from flaap.aero.strip import strip_gaf_table                 # noqa: E402
from flaap.aero.gaf import GAFTable                          # noqa: E402
from flaap import flutter as fl                              # noqa: E402

FT = 0.3048
RHO = 1.22557
X_EA = 0.35                       # elastic axis, fraction of chord from the leading edge (SPLINE2 axis, Figure 8-3)


def strip_table(case, kvals):
    mesh, modes = case.mesh, case.modes
    nm = modes.nm
    sid = np.unique(mesh.strip_id)
    Q = np.zeros((len(kvals), nm, nm), complex)
    rows = []
    for s in sid:
        i = np.where(mesh.strip_id == s)[0]
        c = mesh.corners[i]                                        # boxes of this strip (4 chordwise)
        y_in, y_out = c[:, 0, 1].min(), c[:, 1, 1].max()
        x_le = c[:, 0, 0].min()                                    # leading edge at the strip's inboard edge ...
        x_le = 0.5 * (c[:, 0, 0].min() + c[:, 1, 0].min())         # ... and the outboard edge: mean (streamwise strip)
        x_te = 0.5 * (c[:, 3, 0].max() + c[:, 2, 0].max())
        chord = x_te - x_le
        x_ea = x_le + X_EA * chord
        xc = mesh.colloc[i, 0]
        hc, hx = modes.h_c[i], modes.hx_c[i]
        th = -hx.mean(axis=0)                                      # nose-up twist of each mode
        w = (hc + hx * (x_ea - xc)[:, None]).mean(axis=0)         # displacement at the elastic axis
        rows.append((int(s), y_in, y_out, chord, float(np.abs(w).max()), float(np.abs(th).max())))
        if np.abs(w).max() == 0 and np.abs(th).max() == 0:         # root strip: not attached
            continue
        t = strip_gaf_table(np.array([y_in, y_out]), np.vstack([w, w]), np.vstack([th, th]), chord, X_EA, kvals,
                            bref=case.bref, y_tip=y_out, nstrip=1)
        Q += t.Q
    return GAFTable(np.asarray(kvals, float), Q, None, 0.0, case.bref, list(case.names)), rows


def main():
    v, base = config_values(HERE / "config_ha145b_dlm_pk.txt")
    case = build_case(v, base, log=lambda *_: None)
    M, K = np.asarray(case.M, float), np.asarray(case.K, float)
    out = HERE.parent / "output" / "ha145c_strip"
    out.mkdir(parents=True, exist_ok=True)
    L = ["%% BAH wing, exact Theodorsen strip theory (FLAAP flaap.aero.strip), FLAAP modes of ha145b.bdf, density %.5f kg/m3, Mach 0" % RHO,
         "% strips (the six box rows of the DLM mesh): index, y_in, y_out [m], chord [m], max |w|, max |theta| of the modes"]
    # ---- K method with the MKAERO1 table of HA145C (k = 0.0001 .. 1.5) -------------------------------------------
    kt = np.array([0.0001, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.20, 0.50, 1.0, 1.5])
    tab, rows = strip_table(case, kt)
    for r in rows:
        L.append("%%   strip %d  y %.3f - %.3f  chord %.3f  |w| %.3g  |th| %.3g" % r)
    kv = np.array([0.20, 0.16, 0.12, 0.11, 0.10, 0.09, 0.08, 0.07, 0.06, 0.05, 0.04, 0.001, 0.0001])   # FLFACT 3
    res = fl.k_method(M, K, tab, RHO, kvals=kv, track=False)
    L.append("")
    L.append("table k_method_roots   % all roots of the K method sorted by branch: k, V [ft/s], g, f [Hz]")
    L.append("  k  branch  v_fts  g  f_hz")
    for n, k in enumerate(kv):
        for j in range(res.V.shape[1]):
            L.append("  %.4f  %d  %.2f  %.6f  %.5f" % (k, j + 1, res.V[n, j] / FT, res.g[n, j], res.freq[n, j]))
    L.append("end")
    # ---- flutter from a dense K-method sweep (same strip table, k = 1 ... 0.01) -------------------------------------
    kd = np.geomspace(1.0, 0.01, 400)
    td, _ = strip_table(case, np.unique(np.r_[0.0001, 0.001, kd, 1.5]))
    rk = fl.k_method(M, K, td, RHO, kvals=kd, track=True)
    L.append("")
    for p in sorted(rk.points, key=lambda p: p.velocity)[:4]:
        L.append("k_method_point  %s  V_fts %.2f  f_hz %.4f  k %.4f" % (p.kind, p.velocity / FT, p.freq_hz, p.k))
    c = rk.critical()
    if c is not None:
        L.append("flutter_k_velocity_fts   %.2f" % (c.velocity / FT))
        L.append("flutter_k_freq_hz        %.4f" % c.freq_hz)
    # ---- PK method with the exact Theodorsen function (HA145D uses PK with the Jones approximation) ----------------
    tpk, _ = strip_table(case, np.array([0.0, 0.001, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 1.5]))
    rp = fl.pk_method(M, K, tpk, RHO, np.linspace(100.0, 600.0, 501))
    for p in sorted(rp.points, key=lambda p: p.velocity)[:4]:
        L.append("pk_method_point  %s  V_fts %.2f  f_hz %.4f  k %.4f" % (p.kind, p.velocity / FT, p.freq_hz, p.k))
    # ---- PK method with W. P. Jones' approximation of C(k) (HA145D: PAERO4 CIRC = 2, AEFACT 2: 1, -.165, .041, -.335, .32) ----
    import flaap.aero.strip as strip_mod
    exact = strip_mod.theodorsen

    def jones(k):
        k = np.asarray(k, float)
        ks = np.where(k > 0, k, 1.0)
        c = 1.0 - 0.165 / (1.0 - 1j * 0.041 / ks) - 0.335 / (1.0 - 1j * 0.32 / ks)
        return np.where(k > 0, c, 1.0 + 0j)
    strip_mod.theodorsen = jones
    try:
        tj, _ = strip_table(case, np.array([0.0, 0.001, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.20, 0.50, 1.0, 1.5]))
        rj = fl.pk_method(M, K, tj, RHO, np.linspace(100.0, 600.0, 501))
        for p in sorted(rj.points, key=lambda p: p.velocity)[:3]:
            L.append("pk_jones_point  %s  V_fts %.2f  f_hz %.4f  k %.4f" % (p.kind, p.velocity / FT, p.freq_hz, p.k))
    finally:
        strip_mod.theodorsen = exact
    # ---- static divergence (k -> 0): K x = q Q(0) x, every positive eigenvalue ---------------------------------------
    import scipy.linalg as sl
    Q0 = np.real(tpk.Q[0])
    lam = sl.eigvals(K, Q0)
    q = np.sort(lam.real[(np.abs(lam.imag) < 1e-8 * np.abs(lam)) & (lam.real > 0)])
    for n, qq in enumerate(q[:4]):
        L.append("static_divergence_%d_velocity_fts  %.2f   (q %.1f Pa)" % (n + 1, np.sqrt(2 * qq / RHO) / FT, qq))
    (out / "strip_results.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[:9]))
    print("\n".join(L[-14:]))


if __name__ == "__main__":
    main()
