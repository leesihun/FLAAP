"""Fixed-Mach tunnel path for the BACT cases: flutter dynamic pressure and closed-loop stability versus q.

In a variable-density tunnel (TDT, air or R-12) the Mach number and so the air speed are held and the density is raised
to raise q.  FLAAP's `model ase` sweeps the speed at a fixed density, so the tunnel path is run here through the same
route: the config is run once (plant, DLM table, rational approximation, control law as in the config), the built
ASEModel is picked up, and for each q a new ASEModel with rho = 2 q / V0^2 at V0 = M a is built from the SAME modal /
GAF / RFA plant (`flaap.ase.ASEModel(system, actuators, sensors, rho)`: the density enters only there).

    python bact_tunnel_scan.py config_bact_law3_M077.txt   (the config's `speed_of_sound` and `mach` give V0)

Outputs (next to the config's output_dir, `<tag>_tunnel.txt` and `<tag>_tunnel.png`):
  open-loop flutter q_f and frequency (root of the open-loop state matrix crossing Re = 0 at V0, bisection on q),
  closed-loop first instability q (if any up to q_max) and the damping / frequency of the closed-loop roots at the
  test dynamic pressures, loop gain / phase margins at the test dynamic pressures.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

PSF = 47.88025898          # Pa per lb/ft^2

import flaap.ase as ASE                                      # noqa: E402
import flaap.launcher.ase_routes as AR                       # noqa: E402
from flaap.launcher import run_config                        # noqa: E402


def capture(cfg: Path, overrides: dict):
    """Run the config in mode `statespace` (cheap) and return (ASEModel, controller, config values)."""
    store = {}
    orig_ctl = AR._controller

    def wrap_ctl(*a, **k):
        r = orig_ctl(*a, **k)
        store["ctl"] = r[0]
        return r

    class Rec(ASE.ASEModel):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            store["ase"] = self

    AR._controller = wrap_ctl
    ASE.ASEModel = Rec
    try:
        ov = dict(mode="statespace", plots=False, statespace_velocities=[100.0])
        ov.update(overrides)
        res = run_config(cfg, output_dir=ov.pop("output_dir", None), verbose=False, overrides=ov)
    finally:
        AR._controller = orig_ctl
        ASE.ASEModel = ASE.ASEModel.__mro__[1]
    return store["ase"], store["ctl"], res


def roots(ase, V, ctl, gain=1.0):
    return np.linalg.eigvals(ase.closed_loop(V, ctl, gain, gust=False, extra_outputs=[]).A)


def worst(ev):
    k = int(np.argmax(ev.real))
    lam = ev[k]
    return lam.real, abs(lam.imag) / (2 * np.pi)


def structural_damping(ev, fmin=1.0, fmax=12.0):
    """Least-damped oscillatory root with f in [fmin, fmax] Hz: (zeta, f)."""
    ev = ev[(ev.imag > 0)]
    f = ev.imag / (2 * np.pi)
    ev = ev[(f > fmin) & (f < fmax)]
    if ev.size == 0:
        return np.nan, np.nan
    z = -ev.real / np.abs(ev)
    k = int(np.argmin(z))
    return z[k], ev[k].imag / (2 * np.pi)


def bisect_q(fun, q_lo, q_hi, tol=0.05):
    """Smallest q in [q_lo, q_hi] [psf] with fun(q) >= 0 (fun < 0 at q_lo); None if fun(q_hi) < 0 too."""
    if fun(q_hi) < 0:
        return None
    lo, hi = q_lo, q_hi
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if fun(mid) >= 0:
            hi = mid
        else:
            lo = mid
    return hi


def first_crossing(fun, q_grid):
    prev = None
    for q in q_grid:
        v = fun(q)
        if prev is None and v >= 0:          # already unstable at the lowest q of the grid
            return float(q)
        if prev is not None and prev < 0 <= v:
            return bisect_q(fun, q_prev, q)
        prev, q_prev = v, q
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("config")
    ap.add_argument("--qmax", type=float, default=450.0)
    ap.add_argument("--q-test", default="100,150,200,225")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--gain-test-q", type=float, default=None)
    a = ap.parse_args()
    cfg = Path(a.config).resolve()
    from flaap.launcher.parser import parse_config
    pc = parse_config(str(cfg))
    vals = pc.values
    scan_dir = (cfg.parent / str(vals.get("output_dir", "../output"))).resolve() / "scan_statespace"
    ase0, ctl, res = capture(cfg, {"output_dir": str(scan_dir)})
    mach = float(vals["mach"])
    snd = float(vals["speed_of_sound"])
    V0 = mach * snd
    tag = a.tag or cfg.stem.replace("config_", "")
    outdir = (cfg.parent / str(vals.get("output_dir", "../output"))).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    sysm, acts, sens = ase0.system, ase0.actuators, ase0.sensors

    def model(q_psf):
        rho = 2.0 * q_psf * PSF / V0 ** 2
        return ASE.ASEModel(sysm, acts, sens, rho)

    open_f = lambda q: worst(roots(model(q), V0, None))[0]                  # noqa: E731
    qgrid = np.arange(20.0, a.qmax + 1e-9, 10.0)
    L = [f"% BACT tunnel path at fixed Mach: {tag}", f"% config {cfg.name}; Mach {mach}; speed of sound {snd} m/s; "
         f"V0 = {V0:.3f} m/s", "kind tunnel_scan", f"mach {mach}", f"speed_of_sound {snd}", f"V0 {V0:.5f}"]
    qf = first_crossing(open_f, qgrid)
    if qf is not None:
        sig, f = worst(roots(model(qf + 0.01), V0, None))
        L += [f"open_flutter_q_psf {qf:.3f}", f"open_flutter_freq_hz {f:.4f}",
              f"open_flutter_rho_kg_m3 {2 * qf * PSF / V0 ** 2:.5f}"]
        print(f"open loop flutter q = {qf:.2f} psf, {f:.3f} Hz")
    else:
        L += ["open_flutter_q_psf none"]
        print("open loop: no flutter up to", a.qmax)
    if ctl is not None:
        cl_f = lambda q: worst(roots(model(q), V0, ctl))[0]                  # noqa: E731
        qc = first_crossing(cl_f, qgrid)
        if qc is not None:
            sig, f = worst(roots(model(qc + 0.01), V0, ctl))
            L += [f"closed_instability_q_psf {qc:.3f}", f"closed_instability_freq_hz {f:.4f}"]
            print(f"closed loop first instability q = {qc:.2f} psf, {f:.3f} Hz")
        else:
            L += [f"closed_instability_q_psf none_up_to_{a.qmax:g}"]
            print("closed loop: stable up to", a.qmax)
        L.append("table points records")
        L.append("  q_psf  open_max_re  open_zeta_struct  open_f_hz  closed_max_re  closed_zeta_struct  closed_f_hz"
                 "  gm_upper_db  gm_lower_db  pm_deg  closed_stable  sigma_min_1pL  phase_stable_lo_deg  phase_stable_hi_deg")
        for q in [float(x) for x in a.q_test.split(",")]:
            m = model(q)
            eo, ec = roots(m, V0, None), roots(m, V0, ctl)
            zo, fo = structural_damping(eo)
            zc, fc = structural_damping(ec)
            cut = [c for c in m.commands][0]
            mg = m.cut_margins(V0, ctl, cut)
            Ls, ws = mg.L, mg.w
            alpha = float(np.min(np.abs(1.0 + Ls)))
            Tb = m.broken_loop(V0, ctl, [cut], 1.0)
            poles = np.linalg.eigvals(Tb.A)
            stable_phi = [p for p in range(-180, 181, 5)
                          if ASE.loop_margins(Ls * np.exp(1j * np.deg2rad(p)), ws, poles=poles).nyquist_stable]
            plo, phi_ = (min(stable_phi), max(stable_phi)) if stable_phi else (np.nan, np.nan)
            L.append(f"  {q:g} {worst(eo)[0]:.5g} {zo:.5g} {fo:.5g} {worst(ec)[0]:.5g} {zc:.5g} {fc:.5g} "
                     f"{mg.gm_upper_db:.4g} {mg.gm_lower_db:.4g} {mg.pm:.4g} {bool(mg.closed_loop_stable)} "
                     f"{alpha:.4g} {plo:g} {phi_:g}")
        L.append("end")
        L.append("table curve records")
        L.append("  q_psf  open_max_re  closed_max_re")
        curve = []
        for q in np.arange(20.0, a.qmax + 1e-9, 10.0):
            m = model(q)
            curve.append((q, worst(roots(m, V0, None))[0], worst(roots(m, V0, ctl))[0]))
            L.append(f"  {q:g} {curve[-1][1]:.5g} {curve[-1][2]:.5g}")
        L.append("end")
        # stable range of the loop gain
        qg = a.gain_test_q or 200.0
        m = model(qg)
        gs = np.array([0.1, 0.25, 0.5, 1, 2, 3, 5, 7, 10, 15, 20])
        L.append(f"table gain_scan_q{qg:g} records")
        L.append("  gain  closed_max_re  stable")
        for g in gs:
            mr = worst(roots(m, V0, ctl, g))[0]
            L.append(f"  {g:g} {mr:.5g} {mr < 0}")
        L.append("end")
    if ctl is not None:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            cv = np.array(curve)
            fig, ax = plt.subplots(figsize=(6.4, 3.8))
            ax.plot(cv[:, 0], cv[:, 1], "r-", label="open loop")
            ax.plot(cv[:, 0], cv[:, 2], "b-", label="closed loop, law 3")
            ax.axhline(0, color="k", lw=0.6)
            ax.axvline(200, color="gray", ls="--", lw=0.8)
            ax.text(201, ax.get_ylim()[1] * 0.8, "tunnel limit 200 psf", fontsize=7, color="gray")
            ax.set_xlabel("dynamic pressure q [psf] at Mach %.2f" % mach)
            ax.set_ylabel("largest real part of the roots [1/s]")
            ax.set_ylim(-3, 6)
            ax.set_title(f"{tag}: stability along the tunnel path (FLAAP)", fontsize=9)
            ax.legend(fontsize=8)
            ax.grid(alpha=0.3)
            fig.tight_layout()
            fig.savefig(outdir / f"{tag}_tunnel.png", dpi=130)
            plt.close(fig)
        except Exception as exc:                      # plotting must never lose the numbers
            print("plot failed:", exc)
    (outdir / f"{tag}_tunnel.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("wrote", outdir / f"{tag}_tunnel.txt")


if __name__ == "__main__":
    main()
