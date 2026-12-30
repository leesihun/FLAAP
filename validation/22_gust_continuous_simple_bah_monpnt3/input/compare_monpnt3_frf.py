"""BAH aircraft (wing + tail), SOL 146 continuous-gust deck of pyNastran models/aero/monpnt3: frequency response of the
integrated aerodynamic loads (monitor AEROSG2D) of FLAAP against the MSC Nastran f06.

Run from the repository root:
    python -X utf8 validation/22_gust_continuous_simple_bah_monpnt3/input/compare_monpnt3_frf.py
Writes output/monpnt3_frf_compare.txt.  FLAAP numbers are the exact solve on the tabulated GAFs (k_list = the k of the 10
frequency lines, no interpolation): gust force q Qg(k) WG, motion force q Q(k) eta with eta from
[-w^2 M + i w C + K (1 + i g) - q Q] eta = q Qg WG; boxes moved to the CD 2 frame about its origin (MONPNT1 AERO_A of the
*_flaap.bdf, added to the original deck).  Option  --extrap  repeats the solve with the MKAERO1 k of the deck and AERO
VELOCITY 1.0 (k = w b / 1 up to 126) with the table extrapolated linearly / quadratically (hypothesis test)."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import interp1d

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from flaap import gust as G                                   # noqa: E402
from flaap.launcher import runner as RN                       # noqa: E402
from flaap.launcher import run_config                         # noqa: E402
from flaap.loads import aero_load_table, monitor_views        # noqa: E402

CFG = HERE / "config_bah_monpnt3_gust.txt"
OUT = HERE.parent / "output"
WG, V0, Q0 = 1.1962e-4, 200.0, 24500.0
COMP = {"CZ": "Fz", "CMX": "Mx", "CMY": "My"}


def read_reference():
    ref, cur = {}, None
    for ln in (HERE / "reference_nastran_sol146_f06_aerosg2d.txt").read_text().splitlines():
        if ln.startswith("table "):
            cur = ln.split("_")[-1].strip(); ref[cur] = []
        elif ln.startswith("end"):
            cur = None
        elif cur and not ln.startswith("%"):
            v = [float(x) for x in ln.split()]
            ref[cur].append(dict(f=v[0], FLEX=complex(v[1], v[2]), GUST=complex(v[3], v[4]), TOTAL=complex(v[5], v[6]),
                                 INERTIAL=complex(v[7], v[8])))
    return ref


def build(overrides):
    cap = {}
    oa, of = RN._attach_monitors, G.turbulence_frf

    def spy_a(out, case, sysm, tab, mons):
        cap.update(case=case, tab=tab, mons=mons)
        return oa(out, case, sysm, tab, mons)

    def spy_f(system, V, rho, omega, outputs, **kw):
        cap.update(system=system, V=V, rho=rho, kw=kw, outputs=list(outputs))
        cap["H"] = of(system, V, rho, omega, outputs, **kw)
        return cap["H"]
    RN._attach_monitors, G.turbulence_frf = spy_a, spy_f
    try:
        run_config(CFG, output_dir=str(OUT / "monpnt3_compare_run"), verbose=False, overrides=overrides)
    finally:
        RN._attach_monitors, G.turbulence_frf = oa, of
    return cap


def solve(cap, V, q, kfun):
    """Per-frequency gust / flexible / total aero of the AERO_A monitor, per unit RLOAD (gust alpha = WG)."""
    tab, case, mons, system = cap["tab"], cap["case"], cap["mons"], cap["system"]
    kw = cap["kw"]
    g, C0, ns = float(kw.get("g") or 0.0), np.asarray(kw["C"], float), system.ns
    labels, rows, rows_g = aero_load_table(tab, case.mesh, monitor_views(mons, False))
    res = {}
    for f in range(0, 11):
        w = 2 * np.pi * f
        k = w * tab.bref / V
        Q, Qg, R, Rg = kfun(tab.Q, k), kfun(tab.Qg, k), kfun(rows, k), kfun(rows_g, k)
        Z = -w * w * system.M + 1j * w * C0 + system.K * (1 + 1j * g) - q * Q[:ns, :ns]
        eta = np.linalg.solve(Z, q * Qg[:ns] / V) if f > 0 else np.zeros(ns, complex)
        A = WG * V
        for c, fc in COMP.items():
            i = labels.index("AERO_A." + fc + ".aero")
            gust = q * Rg[i] / V * A
            flex = q * (R[i, :ns] @ eta) * A
            res[(c, f)] = dict(GUST=gust, FLEX=flex, TOTAL=gust + flex)
    return res, tab


def table(res, ref, title, lines, fl=(0, 1, 2, 3, 5, 7, 10)):
    lines.append(title)
    lines.append("  comp  col    f[Hz]   Nastran f06 (re, im)                  FLAAP (re, im)                      |FLAAP|/|Nastran|-1   phase diff [deg]")
    for c in COMP:
        for col in ("GUST", "FLEX", "TOTAL"):
            for f in fl:
                if f == 0 and col != "GUST":
                    continue                    # FLEX / TOTAL at 0 Hz: free-body, not solved (singular K)
                r, x = ref[c][f][col], res[(c, f)][col]
                dm = (abs(x) / abs(r) - 1) * 100 if abs(r) > 1e-8 else float("nan")
                dp = np.degrees(np.angle(x / r)) if abs(r) > 1e-8 and abs(x) > 1e-12 else float("nan")
                lines.append(f"  {c:4s} {col:5s} {f:6d}   {r.real:+.4e} {r.imag:+.4e}   {x.real:+.4e} {x.imag:+.4e}   {dm:+12.3f} %   {dp:+8.2f}")


def main():
    ref = read_reference()
    out = ["% FLAAP vs MSC Nastran f06, BAH aircraft monpnt3 deck, integrated aerodynamic loads AEROSG2D (CD 2 about its origin), per unit RLOAD amplitude",
           "% FLAAP: exact tabulated-GAF solve at the k of the frequency lines (velocity 200 m/s, q 24500 Pa, WG 1.1962E-4, no SDAMP in the case control -> g 0, 8 modes = 2 rigid + 6 elastic as in the f06)."]
    kl = [0.0, 0.001] + [2 * np.pi * f * 2.0 / V0 for f in range(1, 11)]
    cap = build({"k_list": kl})
    kt = np.asarray(cap["tab"].k)

    def exact(arr, k):
        j = int(np.argmin(abs(kt - k)))
        assert abs(kt[j] - k) < 1e-9, (k, kt)
        return arr[j]
    res, tab = solve(cap, V0, Q0, exact)
    table(res, ref, "[1] V = 200 m/s (physical reduced frequency k = w b / V, b = 2 m)", out)
    labels, rows, rows_g = aero_load_table(tab, cap["case"].mesh, monitor_views(cap["mons"], False))
    i = labels.index("AERO_A.Fz.aero")
    out.append("")
    out.append("[2] |gust force Fz| of the DLM table for any k between 0 and 0.628 (the k of 0..10 Hz at V = 200): max %.1f N (at k = 0); Nastran f06 |GUST CZ|: %s N at 1..10 Hz"
               % (np.max(np.abs(Q0 * rows_g[:, i] * WG)), ", ".join(f"{abs(ref['CZ'][f]['GUST']):.0f}" for f in range(1, 11))))
    if "--extrap" in sys.argv:
        for mode in ("linear", "quadratic"):
            kl2 = [0.0, 0.001, 0.05, 0.10, 0.20, 0.50, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 10.0]
            cap2 = build({"k_list": kl2, "velocity": 1.0, "density": 2 * Q0, "turbulence_frequencies": [1, 10, 10]})
            kt2 = np.asarray(cap2["tab"].k)

            def ext(arr, k, mode=mode, kt2=kt2):
                if mode == "linear":
                    return interp1d(kt2, arr, axis=0, kind="linear", fill_value="extrapolate")(k)
                sl = slice(-3, None)
                sh = arr.shape[1:]
                flat = arr[sl].reshape(3, -1)
                pr, pi = np.polyfit(kt2[sl], flat.real, 2), np.polyfit(kt2[sl], flat.imag, 2)
                v = np.array([np.polyval(pr[:, c], k) + 1j * np.polyval(pi[:, c], k) for c in range(flat.shape[1])])
                return v.reshape(sh)
            r2, _ = solve(cap2, 1.0, Q0, ext)
            table(r2, ref, f"[3] AERO VELOCITY 1.0 (k = w b up to 126), MKAERO1 table k <= 10 extrapolated {mode}", out, fl=(1, 5, 10))
    (OUT / "monpnt3_frf_compare.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out[:40]))


if __name__ == "__main__":
    main()
