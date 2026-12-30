"""Analysis driver of the all-movable tail case (uses the FLAAP freeplay route's plant through the launcher).

Builds the plant of a config (modal + GAF + freeplay element, nothing else is run), then
  fig8(...)   rms root rotation and tip velocity versus speed, alpha0 = 0 and 2 deg, four gaps (Tang & Dowell Fig. 8)
  table6(...) speed above which the LCO disappears, alpha0 = 1..8 deg, four gaps (Tang & Dowell Table 6)
Run from the case folder:  python tail_run.py <config> <outdir> [fig8|table6|both]
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, REPO)

from flaap.launcher import nonlinear_routes as NR            # noqa: E402
from flaap.launcher import run_config                         # noqa: E402
from flaap.nonlinear import Freeplay, lco_from_history        # noqa: E402
from flaap.nonlinear_fe import modal_rows                     # noqa: E402


class _Got(Exception):
    pass


def get_plant(cfg, outdir, overrides=None):
    box = {}
    ob, ok = NR._build_elements, NR._keep

    def build(out, case, items, v):
        box["case"] = case
        return ob(out, case, items, v)

    def keep(out, key, value):
        box["m"], box["rho"], box["v"] = value
        raise _Got()
    NR._build_elements, NR._keep = build, keep
    try:
        try:
            run_config(cfg, output_dir=outdir, verbose=False, overrides=overrides)
        except _Got:
            pass
    finally:
        NR._build_elements, NR._keep = ob, ok
    return box["m"], box["rho"], box["v"], box["case"]


def set_gap(m, gap_deg):
    e = m.elements[0]
    e.law = Freeplay(e.K_ref, np.radians(gap_deg), 0.0)
    m.nl = e.law


def rms(t, y, frac=0.4):
    sel = t >= t[-1] - frac * (t[-1] - t[0])
    return float(np.std(y[sel])), float(np.sqrt(np.mean(y[sel] ** 2))), float(np.mean(y[sel]))


def _one(m, rho, V, alpha0_deg, gap_deg, probe, amp_deg, t_end, dt):
    amp = np.radians(amp_deg)
    if alpha0_deg:
        r = m.simulate_preloaded(V, rho, np.radians(alpha0_deg), t_end, dt, amps=[amp], integrator="RK45")
    else:
        r = m.simulate(V, rho, t_end, x0=m.initial_amplitudes(V, rho, [amp]), dt=dt)
    d = np.degrees(r.deltas[:, 0])
    li = lco_from_history(r.t, r.deltas[:, 0])
    sel = r.t >= r.t[-1] - 0.2 * (r.t[-1] - r.t[0])
    amp_end = 0.5 * float(np.ptp(d[sel]))
    alive = (li.kind in ("lco", "irregular", "growing") or r.diverged) and amp_end > 0.05 * gap_deg
    s_d, t_d, mean_d = rms(r.t, d)
    out = dict(V=V, alpha0=alpha0_deg, gap=gap_deg, init_deg=amp_deg, kind=li.kind, alive=bool(alive),
               f=float(li.frequency), rms_root_deg=s_d, rms_root_total_deg=t_d, mean_root_deg=mean_d,
               halfpp_root_deg=float(np.degrees(li.amplitude)),
               static_deg=float(np.degrees(getattr(r, "delta_static", [0.0])[0])), status=r.status)
    if probe is not None:
        out["rms_tip_vel"] = rms(r.t, r.etad @ probe)[0]
        out["rms_tip_disp"] = rms(r.t, r.eta @ probe)[0]
    return out


#: initial root deflections (x the half-gap) tried at every point; the response that keeps oscillating is taken
#: (a limit cycle with a finite basin needs a large enough start; the paper starts at +delta)
INITS = (1.0, 3.0, 10.0, -1.0, -3.0, -10.0)


def run_point(m, rho, V, alpha0_deg, gap_deg, probe, t_end=10.0, dt=2e-3, inits=INITS):
    """Time marching at one speed.  The first start (list ``inits`` x half-gap, from the steady state of the angle of
    attack) whose response keeps oscillating is returned (``alive``); else the last one (decayed).  The positive
    starts are tried first; at alpha0 = 0 the negative ones are the mirror image and are skipped."""
    set_gap(m, gap_deg)
    last = None
    for k in inits:
        if alpha0_deg == 0 and k < 0:
            continue
        last = _one(m, rho, V, alpha0_deg, gap_deg, probe, k * gap_deg, t_end, dt)
        if last["alive"]:
            return last
    return last


def fig8(m, rho, probe, speeds, outdir, **kw):
    rows = []
    for a0 in (0.0, 2.0):
        for g in (0.1, 0.25, 0.5, 1.0):
            for V in speeds:
                rows.append(run_point(m, rho, float(V), a0, g, probe, **kw))
                print("fig8", rows[-1]["alpha0"], g, V, rows[-1]["kind"], round(rows[-1]["rms_root_deg"], 4), flush=True)
    json.dump(rows, open(os.path.join(outdir, "fig8_runs.json"), "w"), indent=0)
    return rows


def table6(m, rho, probe, outdir, speeds=None, **kw):
    speeds = np.arange(2.0, 23.01, 1.0) if speeds is None else speeds
    res = {}
    allrows = []
    for a0 in (1.0, 2.0, 4.0, 6.0, 8.0):
        for g in (0.1, 0.25, 0.5, 1.0):
            alive = []
            for V in speeds:
                r = run_point(m, rho, float(V), a0, g, probe, **kw)
                allrows.append(r)
                alive.append(r["alive"])
            alive = np.array(alive)
            if not alive.any():
                u = 0.0
            else:
                last = int(np.nonzero(alive)[0].max())
                u = float(speeds[last + 1]) if last < speeds.size - 1 else None   # None: LCO up to the last speed
            res[f"{a0:g}/{g:g}"] = u
            print("table6", a0, g, u, "".join("x" if a else "." for a in alive), flush=True)
    json.dump({"table6": res, "runs": allrows}, open(os.path.join(outdir, "table6_runs.json"), "w"), indent=0)
    return res


if __name__ == "__main__":
    cfg, outdir = sys.argv[1], sys.argv[2]
    what = sys.argv[3] if len(sys.argv) > 3 else "both"
    os.makedirs(outdir, exist_ok=True)
    m, rho, v, case = get_plant(cfg, os.path.join(outdir, "plant_build"))
    probe = modal_rows(case, int(v.get("probe_node", 41)), int(v.get("probe_comp", 3)), m.system.ns)
    if what in ("fig8", "both"):
        fig8(m, rho, probe, np.arange(3.0, 22.1, 3.0), outdir)
    if what in ("table6", "both"):
        table6(m, rho, probe, outdir)
