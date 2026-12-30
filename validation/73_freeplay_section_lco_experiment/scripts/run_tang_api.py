"""(copy of research/run_2026-12-13/freeplay_exp/scripts/run_tang_rms.py; adds the absolute flap angle alpha+beta, path made relative)
Tang & Dowell 2016 sect. 3.1: LCO rms amplitudes (plunge, pitch, flap) and flap frequency vs flow speed, from the
FLAAP freeplay model (same plant, nonlinearity and time marcher as the freeplay route, called through the Python API
because the route writes only the hinge amplitude).  python -I run_tang_rms.py <variant: main|mh3625|rho1180> <direction up|down> [out.json]
Normalisation of the paper (p. 11): pitch and flap rms / (2 delta); plunge rms / (2 delta_rad * b)."""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", ".."))); sys.path.insert(0, HERE)
import numpy as np
import tang_params as T
from flaap.models.typical_section import section_system
from flaap.nonlinear import NonlinearAeroelastic, Freeplay, lco_from_history

variant = sys.argv[1] if len(sys.argv) > 1 else "main"
direction = sys.argv[2] if len(sys.argv) > 2 else "up"
mt = 3.625 if variant == "mh3625" else 3.525
rho = 1.18 if variant == "rho1180" else 1.225
sec = T.section(m_total=mt, rho=rho)
sysm, _ = section_system(sec, flap="structural")
d0 = np.radians(T.DELTA_DEG)
m = NonlinearAeroelastic(sysm, "beta", Freeplay(sec.K_beta, d0))
names = m.names
ih, ia, ib = names.index("h"), names.index("alpha"), names.index("beta")
Vs = np.r_[np.arange(1.0, 13.0, 1.0), np.arange(13.0, 16.0, 0.25), np.arange(16.0, 30.01, 1.0)]
if direction == "down":
    Vs = Vs[::-1]
t_end, dt = 40.0, 0.002
seed = dict(beta=2 * d0 * 1.0)      # initial flap rotation = the full gap 2 delta
if direction == "fresh_h":
    seed = dict(h=0.5 * 2 * d0 * sec.b)      # initial plunge instead of flap
cont = direction in ("up", "down")
rows = []
xprev = None
t0 = time.time()
for V in Vs:
    xi = xprev if (cont and xprev is not None) else seed
    r = m.simulate(V, rho, t_end, x0=xi, dt=dt)
    sel = r.t >= 0.6 * r.t[-1]
    eta = r.eta[sel]
    ab = eta[:, ia] + eta[:, ib]                      # absolute flap angle (relative to the free stream), as in the 2026-12-14 correction
    rms = np.sqrt(np.mean((eta - eta.mean(0)) ** 2, axis=0))
    info = lco_from_history(r.t, r.delta)
    amp_beta_pk = float(info.amplitude)
    state = info.kind
    row = dict(V=float(V), kind=state, f_Hz=float(info.frequency), growth=float(info.growth),
               beta_peak_deg=float(np.degrees(amp_beta_pk)),
               rms_h=float(rms[ih]), rms_alpha=float(rms[ia]), rms_beta=float(rms[ib]),
               n_h=float(rms[ih] / (2 * d0 * sec.b)), n_alpha=float(rms[ia] / (2 * d0)), n_beta=float(rms[ib] / (2 * d0)),
               n_beta_abs=float(ab.std() / (2 * d0)), n_beta_incl_mean=float(np.sqrt(np.mean(eta[:, ib] ** 2)) / (2 * d0)))
    rows.append(row)
    xprev = r.x[-1].copy()
    if np.max(np.abs(r.delta[sel])) < 0.05 * d0 or state == "growing" or not np.all(np.isfinite(r.x[-1])):
        xprev = None                       # decayed / diverged: fresh seed at the next speed
    print(f"V={V:6.2f} {state:9s} f={row['f_Hz']:6.2f} Hz  n_h={row['n_h']:.3f} n_a={row['n_alpha']:.3f} n_b={row['n_beta']:.3f}  peak_b={row['beta_peak_deg']:.2f} deg", flush=True)
out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "..", "output", "tang_api", f"tang_rms_{variant}_{direction}.json")
os.makedirs(os.path.dirname(out), exist_ok=True)
json.dump(rows, open(out, "w"), indent=1)
print("elapsed", time.time() - t0, "->", out)
