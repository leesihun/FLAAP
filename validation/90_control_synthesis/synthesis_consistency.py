"""LQR / LQG / H-infinity control synthesis: analytic identities and internal consistency of flaap.control_synthesis.

There is NO experimental and NO other-code reference for this capability in the repository.  Every check below is an
analytic identity (closed-form scalar Riccati solutions, separation principle) or an internal consistency check
(independent H-infinity norm by grid and by Hamiltonian bisection, closed-loop stability); none of it is a validation
against measured data.  The report places it under "consistency", not under validation.

Checks
  a) scalar LQR against the closed-form Riccati solution (1e-10)
  b) LQG separation principle: eig(closed loop) = eig(A - BK) U eig(A - LC) (1e-8), SISO and 2-input
  c) H-infinity state feedback: scalar closed-form gamma_opt (stable and unstable scalar plant), a 4-state
     lightly damped aeroelastic-like plant (stable and flutter-unstable), a cross-term case (Dzu'Cz != 0);
     achieved closed-loop norm <= gamma (1 % tolerance); LQR stabilises an unstable 2-mode plant (one RHP pole)
  d) a real FLAAP ASE plant (typical section, flutter-unstable at 12 m/s): LQR and LQG closed loops, loop margins
     with flaap.ase.loop_margins / ASEModel.margins
  e) refusals (InputError with field names)

The case must be registered in validation/_layout.py (CASES / FILE_CASE) once that registry returns; it does not
exist in the tree now, so the log is written to validation/90_control_synthesis/output/ directly.

Run:  python validation/90_control_synthesis/synthesis_consistency.py
"""
from __future__ import annotations

import io
import os
import sys
import time
from pathlib import Path

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))

from flaap import ase                                              # noqa: E402
from flaap import control_synthesis as cs                          # noqa: E402
from flaap.errors import InputError                                # noqa: E402

LOG = io.StringIO()
RESULTS = []


def say(s: str = "") -> None:
    print(s)
    LOG.write(s + "\n")


def check(name: str, ok: bool, detail: str) -> None:
    RESULTS.append((name, bool(ok)))
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def sortc(x):
    x = np.asarray(x, complex)
    return x[np.lexsort((x.imag, x.real))]


def max_pole_diff(a, b):
    a, b = sortc(a), sortc(b)
    return float(np.max(np.abs(a - b))) if a.size == b.size else np.inf


def modal_plant(w, zeta, K_off, C_off, Bu, Bw, outs=None):
    """Two-mode second-order plant  q'' + Cd q' + Ks q = Bu u + Bw w  with named signals; states [q1 q2 q1' q2']."""
    w = np.asarray(w, float)
    Ks = np.diag(w ** 2) + np.asarray(K_off, float)
    Cd = np.diag(2 * np.asarray(zeta) * w) + np.asarray(C_off, float)
    n = len(w)
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-Ks, -Cd]])
    B = np.vstack([np.zeros((n, 2)), np.column_stack([Bu, Bw])])
    C = np.block([[np.eye(n), np.zeros((n, n))]])
    return ase.ss(A, B, C, np.zeros((n, 2)), ["u", "w"], ["y1", "y2"],
                  states=["q1", "q2", "qd1", "qd2"])


# ----------------------------------------------------------------------
say("LQR / LQG / H-infinity control synthesis: consistency checks (no experimental or other-code reference)")
say("module: flaap/control_synthesis.py   (numpy + scipy only)")
t_all = time.time()

# ======================================================================
say("\n(a) scalar LQR against the closed form")
say("    x' = a x + b u, J = int q x^2 + r u^2:  P = r (a + sqrt(a^2 + q b^2/r)) / b^2,  K = b P / r")
worst_P = worst_K = 0.0
for a, b, q, r in [(-1.0, 1.0, 1.0, 1.0), (2.0, 0.5, 3.0, 0.2), (0.0, 1.0, 1.0, 4.0), (5.0, -2.0, 0.1, 10.0),
                   (-3.0, 0.2, 100.0, 0.01)]:
    pl = ase.ss([[a]], [[b]], [[1.0]], [[0.0]], "u", "y")
    res = cs.lqr(pl, [[q]], [[r]])
    P = r * (a + np.sqrt(a * a + q * b * b / r)) / b ** 2
    K = b * P / r
    eP, eK = abs(res.P[0, 0] - P) / abs(P), abs(res.K[0, 0] - K) / abs(K)
    worst_P, worst_K = max(worst_P, eP), max(worst_K, eK)
    say(f"    a={a:+.1f} b={b:+.1f} q={q:g} r={r:g}:  P code {res.P[0, 0]:.12g} exact {P:.12g} (rel {eP:.1e}); "
        f"K code {res.K[0, 0]:.12g} exact {K:.12g} (rel {eK:.1e}); pole {res.poles[0].real:+.6f} "
        f"(exact {a - b * K:+.6f})")
check("scalar LQR", max(worst_P, worst_K) < 1e-10, f"max rel error P {worst_P:.2e}, K {worst_K:.2e} (limit 1e-10)")

# ======================================================================
say("\n(b) LQG separation principle")
plantb = modal_plant([10.0, 14.0], [0.02, 0.01], [[0, 20.0], [20.0, 0]], [[0, 0.3], [-0.3, 0]],
                     [0.0, 1.0], [1.0, 0.5])
say(f"    plant: 4 states, 2 inputs (u control, w disturbance), outputs y1 y2; open-loop poles "
    f"{np.round(sortc(plantb.eig()), 4).tolist()}")
Qb = np.diag([50.0, 20.0, 1.0, 1.0])
Rb = np.array([[0.5]])
Wb = np.diag([0.0, 0.0, 1.0, 1.0])
Vb = np.diag([1e-3, 2e-3])
dsg = cs.lqg_design(plantb, Qb, Rb, Wb, Vb, control_inputs="u", outputs=["y1", "y2"])
cl = ase.feedback(plantb, dsg.controller)
pc = np.linalg.eigvals(cl.A)
union = np.r_[dsg.lqr_poles, dsg.kalman_poles]
dif = max_pole_diff(pc, union)
say(f"    LQR poles   {np.round(sortc(dsg.lqr_poles), 5).tolist()}")
say(f"    Kalman poles {np.round(sortc(dsg.kalman_poles), 5).tolist()}")
say(f"    closed loop (ase.feedback) max Re = {pc.real.max():+.5f}, max |pole - union| = {dif:.2e}")
check("LQG separation, plant with noise on w", dif < 1e-8 and pc.real.max() < 0, f"max diff {dif:.2e} (limit 1e-8), stable")
# second case: measured outputs with feedthrough D != 0 and a 2-input law
Bu2 = np.array([[0.0, 0.0], [0.0, 0.0], [1.0, 0.2], [0.1, 1.0]])
Ap = plantb.A
p2 = ase.ss(Ap, Bu2, np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0.0]]), np.array([[0, 0], [0, 0], [0.05, 0.02]]),
            ["u1", "u2"], ["y1", "y2", "y3"], states=plantb.states)
d2 = cs.lqg_design(p2, np.eye(4), np.eye(2), 0.1 * np.eye(4), np.diag([1e-2, 1e-2, 1e-2]))
cl2 = ase.feedback(p2, d2.controller)
pc2 = np.linalg.eigvals(cl2.A)
dif2 = max_pole_diff(pc2, np.r_[d2.lqr_poles, d2.kalman_poles])
say(f"    2-input / 3-output plant with D != 0: max |pole - union| = {dif2:.2e}, max Re {pc2.real.max():+.4f}")
check("LQG separation, 2 inputs, D != 0", dif2 < 1e-8 and pc2.real.max() < 0, f"max diff {dif2:.2e} (limit 1e-8)")

# ======================================================================
say("\n(c) H-infinity state feedback and LQR on lightly damped plants")
say("    scalar closed form.  x' = a x + bw w + b u,  z = [q x; rho u]  (Cz = [q;0], Dzu = [0;rho]).")
say("    Riccati: s X^2 - 2 a X - q^2 = 0 with s = b^2/rho^2 - bw^2/gamma^2; stabilising X = (a + sqrt(a^2 + s q^2))/s;")
say("    X >= 0 and real iff  s q^2 + a^2 >= 0 (a < 0)  or  s > 0 (a >= 0).  Hence")
say("      a <  0:  gamma_opt = bw / sqrt(a^2/q^2 + b^2/rho^2)   (b = 0 gives the open-loop norm q bw/|a|)")
say("      a >= 0:  gamma_opt = rho bw / |b|   (the control must cancel w: lower bound from the u channel)")
worst_g = 0.0
for a, b, bw, q, rho in [(-1.0, 1.0, 1.0, 1.0, 1.0), (1.0, 1.0, 1.0, 1.0, 1.0), (-2.0, 0.5, 3.0, 2.0, 0.7),
                         (0.7, 2.0, 0.4, 5.0, 3.0), (0.0, 1.0, 2.0, 1.0, 1.5)]:
    pl = ase.ss([[a]], [[b]], [[1.0]], [[0.0]], "u", "y")
    res = cs.hinf_state_feedback(pl, [[bw]], [[q], [0.0]], [[0.0], [rho]], tol=1e-4)
    ge = bw / np.sqrt(a * a / q ** 2 + b * b / rho ** 2) if a < 0 else rho * bw / abs(b)
    err = res.gamma / ge - 1.0
    worst_g = max(worst_g, abs(err))
    ok_in = ge <= res.gamma * (1 + 1e-9) and res.gamma <= ge * (1 + 1.5e-4)
    say(f"    a={a:+.1f} b={b:+.1f} bw={bw:g} q={q:g} rho={rho:g}: gamma_opt exact {ge:.8f}, code {res.gamma:.8f} "
        f"(+{err * 100:.4f} %), achieved norm {res.norm:.6f}, pole {res.poles[0].real:+.5f}, bracket ok {ok_in}")
    if not ok_in or res.norm > res.gamma * 1.01 or res.poles[0].real >= 0:
        worst_g = np.inf
check("scalar H-inf gamma_opt (tol 1e-4)", worst_g < 1.5e-4, f"max deviation from closed form {worst_g * 100:.4f} % (limit 0.015 %)")

say("\n    4-state lightly damped aeroelastic-like plants (two modes, aero-type coupling stiffness and damping)")


def hinf_case(label, plant, rho_u=0.5, with_cross=False):
    Bw = plant.B[:, [plant.inputs.index("w")]]
    Cq = np.hstack([np.diag([30.0, 30.0]), np.zeros((2, 2))])               # penalise displacements
    Cqd = np.hstack([np.zeros((2, 2)), np.eye(2)])                          # and rates
    Cz = np.vstack([Cq, Cqd, np.zeros((1, 4))])
    Dzu = np.vstack([np.zeros((4, 1)), [[rho_u]]])
    if with_cross:
        Dzu[0, 0] = 0.3                                                      # Dzu'Cz != 0
    t0 = time.time()
    res = cs.hinf_state_feedback(plant, Bw, Cz, Dzu, control_inputs="u", tol=5e-3)
    t1 = time.time() - t0
    nm, wpk = res.norm, res.w_peak
    nm_h, _ = cs.hinf_norm(res.closed_loop, method="hamiltonian", tol=1e-6)
    ol = cs.hinf_norm(ase.ss(plant.A, Bw, Cz, np.zeros((5, 1)), ["w"], ["z"] * 0 + [f"z{i}" for i in range(5)])) \
        if plant.is_stable() else (np.inf, np.nan)
    unfeas = None
    try:
        cs.hinf_state_feedback(plant, Bw, Cz, Dzu, gamma=res.gamma_lower * 0.999, control_inputs="u")
        unfeas = False
    except InputError:
        unfeas = True
    ok = nm <= res.gamma * 1.01 and res.poles.real.max() < 0 and abs(nm_h / nm - 1) < 1e-4 and unfeas \
        and res.gamma <= res.gamma_lower * 1.0051
    say(f"    {label}: open-loop max Re {plant.eig().real.max():+.5f}; open-loop norm w->z "
        f"{'%.4g' % ol[0] if np.isfinite(ol[0]) else 'inf (unstable)'}")
    say(f"      gamma_opt in ({res.gamma_lower:.6g}, {res.gamma:.6g}] (bracket {res.gamma / res.gamma_lower - 1:.2e}); "
        f"achieved ||T_zw||_inf grid {nm:.6g} @ w = {wpk:.4f} rad/s, Hamiltonian bisection {nm_h:.6g}")
    say(f"      closed-loop max Re {res.poles.real.max():+.5f}; norm/gamma = {nm / res.gamma:.5f}; "
        f"gamma 0.1 % below the bracket is refused: {unfeas}; solve+bisection {t1:.2f} s")
    check(label, ok, f"norm {nm:.5g} <= gamma {res.gamma:.5g} (ratio {nm / res.gamma:.4f}), stable, "
                     f"grid/Hamiltonian agree {abs(nm_h / nm - 1):.1e}")
    return res


# stable, lightly damped, near-coalescence, aero-like coupling
p_stab = modal_plant([10.0, 11.0], [0.004, 0.002], [[0, 6.0], [-4.0, 0]], [[0, 0.02], [0.05, 0]], [0.0, 1.0], [1.0, 0.5])
hinf_case("H-inf, stable lightly damped 2-mode plant", p_stab)
# flutter-like: negative aero damping on one mode gives an unstable complex pair
p_flut = modal_plant([10.0, 11.0], [0.004, 0.002], [[0, 6.0], [-4.0, 0]], [[-0.2, 0.0], [0.0, 0]], [0.0, 1.0], [1.0, 0.5])
hinf_case("H-inf, flutter-unstable 2-mode plant", p_flut)
hinf_case("H-inf, cross term Dzu'Cz != 0", p_flut, with_cross=True)

say("\n    LQR on an unstable 2-mode plant with one pole in the right half plane (divergence-like stiffness coupling)")
p_div = modal_plant([10.0, 14.0], [0.01, 0.01], [[0, 150.0], [150.0, 0]], [[0, 0], [0, 0]], [0.0, 1.0], [1.0, 0.0])
ol = sortc(p_div.eig())
nrhp = int(np.sum(p_div.eig().real > 0))
res_l = cs.lqr(p_div, np.diag([10.0, 10.0, 1.0, 1.0]), [[1.0]], control_inputs="u")
say(f"    open-loop poles {np.round(ol, 4).tolist()}  (RHP count {nrhp})")
say(f"    LQR closed-loop poles {np.round(sortc(res_l.poles), 4).tolist()}, max Re {res_l.poles.real.max():+.4f}")
check("LQR stabilises plant with one RHP pole", nrhp == 1 and res_l.poles.real.max() < 0,
      f"RHP poles {nrhp} -> max Re {res_l.poles.real.max():+.4f}")
chk = cs.closed_loop_poles(p_div, K=res_l.K, control_inputs="u")
check("closed_loop_poles(K) = LQR poles", max_pole_diff(chk, res_l.poles) < 1e-10, f"{max_pole_diff(chk, res_l.poles):.1e}")
# own Hamiltonian solver against scipy: gamma -> huge gives the LQR gain when z = [Q^1/2 x; R^1/2 u] and Bw ~ 0 effect
Cz_q = np.vstack([np.sqrt(10.0) * np.hstack([np.eye(2), np.zeros((2, 2))]), np.sqrt(1.0) * np.hstack([np.zeros((2, 2)), np.eye(2)]),
                  np.zeros((1, 4))])
Dz_q = np.vstack([np.zeros((4, 1)), [[1.0]]])
rh = cs.hinf_state_feedback(p_div, [[1.0], [0.0], [0.0], [0.0]], Cz_q, Dz_q, gamma=1e6, control_inputs="u")
dK = np.max(np.abs(rh.K - res_l.K)) / np.max(np.abs(res_l.K))
check("H-inf Riccati solver -> LQR as gamma -> inf (cross-check of the Schur solver against scipy)", dK < 1e-6,
      f"max rel |K_hinf(gamma=1e6) - K_lqr| = {dK:.2e}")

# ======================================================================
say("\n(d) real FLAAP ASE plant: Vasconcellos/Conner typical section with flap, V = 12 m/s (open loop flutters)")
t0 = time.time()
from flaap.models.typical_section import section_system, vasconcellos2016   # noqa: E402

sec = vasconcellos2016()
sysm, _ = section_system(sec, flap="control")
act = ase.Actuator.second_order("beta", 2 * np.pi * 30.0, 0.7)
sens = [ase.Sensor("pitch", [0.0, 1.0], "disp"), ase.Sensor("plunge", [1.0, 0.0], "disp"),
        ase.Sensor("pitch_rate", [0.0, 1.0], "rate"), ase.Sensor("plunge_rate", [1.0, 0.0], "rate")]
model = ase.ASEModel(sysm, [act], sens, sec.rho)
V = 12.0
plant = model.plant(V, gust=False, extra_outputs=[])
say("    how the plant is obtained (existing API only): section_system(vasconcellos2016(), flap='control') -> "
    "ASEModel(system, [Actuator.second_order('beta', 30 Hz, 0.7)], sensors, rho).plant(12, gust=False, "
    "extra_outputs=[]);")
say(f"    plant: {plant.n} states, inputs {plant.inputs}, outputs {plant.outputs[:4]} + actuator signals; "
    f"build {time.time() - t0:.2f} s")
lam = np.sort_complex(plant.eig())
nrhp = int(np.sum(lam.real > 0))
say(f"    open-loop poles with Re > 0: {np.round(lam[lam.real > 0], 4).tolist()}  (flutter pair, {nrhp} RHP)")
Q = cs.output_weight(plant, [1 / 0.05 ** 2, 1 / 0.03 ** 2], ["pitch", "plunge"]) \
    + 1e-4 * np.diag([0, 0, 0, 0] + [1.0] * (plant.n - 4))
Rcmd = np.array([[1.0 / 0.3 ** 2]])                                    # 0.3 rad flap command costs as 1 unit
res_q = cs.lqr(plant, Q, Rcmd, control_inputs="beta_cmd")
say(f"    LQR: |K| max {np.abs(res_q.K).max():.3g}; closed-loop max Re {res_q.poles.real.max():+.4f}")
check("ASE section: LQR closed loop stable", res_q.poles.real.max() < 0 and nrhp >= 1,
      f"{nrhp} RHP open-loop poles -> max Re {res_q.poles.real.max():+.4f}")
# loop broken at the actuator command: u = -K x  ->  L(s) = K (sI - A)^-1 B (negative feedback 1 + L)
Bu = plant.B[:, [0]]
w = ase.frequency_grid(plant.A, 0.1, 5e3, n=3000)
Ls = np.array([(res_q.K @ np.linalg.solve(1j * wi * np.eye(plant.n) - plant.A, Bu))[0, 0] for wi in w])
m_q = ase.loop_margins(Ls, w, poles=np.linalg.eigvals(plant.A))
say("    LQR state-feedback loop margins (broken at beta_cmd):")
say("      " + m_q.summary().replace("\n", "\n      "))
check("ASE section: LQR loop Nyquist stable", m_q.nyquist_stable, f"P={m_q.P} N_ccw={m_q.N_ccw}")
# analytic property of full-state LQR (Kalman return-difference inequality): GM in [1/2, inf), PM >= 60 deg
check("ASE section: LQR guaranteed margins (gm_lower <= 0.5, PM >= 60 deg)",
      m_q.gm_lower <= 0.5 + 1e-6 and m_q.pm >= 60.0 - 1e-6 and np.isinf(m_q.gm_upper),
      f"gm_lower {m_q.gm_lower:.3f} ({m_q.gm_lower_db:+.2f} dB), PM {m_q.pm:.2f} deg, gm_upper {m_q.gm_upper}")

# LQG from pitch and plunge displacement only (no rates)
W = 1e-2 * np.outer(plant.B[:, 0], plant.B[:, 0]) + 1e-6 * np.eye(plant.n)
Vn = np.diag([(1e-3) ** 2, (1e-3) ** 2])
dl = cs.lqg_design(plant, Q, Rcmd, W, Vn, control_inputs="beta_cmd", outputs=["pitch", "plunge"])
cl_l = ase.feedback(plant, dl.controller)
pcl = np.linalg.eigvals(cl_l.A)
dsep = max_pole_diff(pcl, np.r_[dl.lqr_poles, dl.kalman_poles])
say(f"    LQG (measure pitch, plunge): controller {dl.controller.n} states, inputs {dl.controller.inputs}, "
    f"outputs {dl.controller.outputs}")
say(f"    closed loop (ase.feedback): max Re {pcl.real.max():+.4f}; max |pole - LQR/Kalman union| = {dsep:.2e}")
mm = model.margins(V, dl.controller)
say("    LQG loop margins via ASEModel.margins (loop_margins, broken at beta_cmd):")
say("      " + mm.summary().replace("\n", "\n      "))
clam = np.linalg.eigvals(model.closed_loop(V, dl.controller, gust=False, extra_outputs=[]).A)
say(f"    ASEModel.closed_loop eigenvalues max Re {clam.real.max():+.4f} (same loop through the ASE connect path)")
check("ASE section: LQG closed loop stable", pcl.real.max() < 0 and clam.real.max() < 0 and mm.nyquist_stable,
      f"max Re {pcl.real.max():+.4f} (feedback) / {clam.real.max():+.4f} (ASEModel), Nyquist stable {mm.nyquist_stable}, "
      f"separation diff {dsep:.1e}")
t_d = time.time() - t0
say(f"    (d) runtime {t_d:.1f} s")

# ======================================================================
say("\n(e) refusals (InputError with field name and hint)")


def refuses(label, fn, field):
    try:
        fn()
    except InputError as e:
        ok = e.field_name == field
        say(f"    {label}: InputError field={e.field_name!r}: {str(e)[:110]}...")
        check("refuse " + label, ok, f"field {e.field_name!r} (expected {field!r})")
        return
    except Exception as e:                                           # noqa: BLE001
        check("refuse " + label, False, f"wrong exception {type(e).__name__}: {e}")
        return
    check("refuse " + label, False, "no error raised")


pu = ase.ss([[1.0, 0.0], [0.0, 2.0]], [[1.0], [0.0]], np.eye(2), np.zeros((2, 1)), "u", ["y1", "y2"])
refuses("LQR with unstabilizable plant", lambda: cs.lqr(pu, np.eye(2), [[1.0]]), "control_inputs")
refuses("LQR with R <= 0", lambda: cs.lqr(plantb, np.eye(4), [[0.0]], control_inputs="u"), "R")
refuses("LQR with indefinite Q", lambda: cs.lqr(plantb, -np.eye(4), [[1.0]], control_inputs="u"), "Q")
refuses("Kalman with undetectable plant",
        lambda: cs.kalman(ase.ss([[1.0, 0.0], [0.0, -1.0]], [[1.0], [1.0]], [[0.0, 1.0]], [[0.0]], "u", "y"),
                          np.eye(2), [[1.0]]), "outputs")
refuses("H-inf with Dzu rank deficient", lambda: cs.hinf_state_feedback(
    plantb, [[1.0], [0], [0], [0]], np.eye(4), np.zeros((4, 1)), control_inputs="u"), "Dzu")
refuses("H-inf with unstabilizable plant", lambda: cs.hinf_state_feedback(
    pu, [[1.0], [1.0]], np.eye(2), np.array([[0.0], [0.0]]) + 1.0, control_inputs="u"), "control_inputs")
refuses("H-inf gamma below gamma_opt", lambda: cs.hinf_state_feedback(
    ase.ss([[-1.0]], [[1.0]], [[1.0]], [[0.0]], "u", "y"), [[1.0]], [[1.0], [0.0]], [[0.0], [1.0]], gamma=0.5), "gamma")
refuses("unknown control input name", lambda: cs.lqr(plantb, np.eye(4), [[1.0]], control_inputs="nope"), "control_inputs")

# ======================================================================
nfail = sum(1 for _, ok in RESULTS if not ok)
say(f"\nsummary: {len(RESULTS) - nfail}/{len(RESULTS)} checks passed; total runtime {time.time() - t_all:.1f} s")
out = HERE / "output"
out.mkdir(exist_ok=True)
(out / "synthesis_consistency.log").write_text(LOG.getvalue(), encoding="utf-8")
sys.exit(1 if nfail else 0)
