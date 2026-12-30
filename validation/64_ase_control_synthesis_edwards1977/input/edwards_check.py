"""Edwards (1977, NASA CR-148019) three-DOF section: open-loop roots, zero-state-weighting LQR, closed-loop roots.

Run from the repository root:  python -X utf8 validation/64_ase_control_synthesis_edwards1977/input/edwards_check.py

FLAAP parts used (no own aerodynamics or LQR here):
  flaap.models.typical_section  section structure M, K and the Theodorsen GAFs as a Roger RFA (W. P. Jones 2 lags, the
                                lags of the route, or 4 fitted lags) -> flaap.timedomain.AeroelasticSystem
  flaap.control_synthesis.lqr   the LQR of the route's mode synthesis
The plant is Edwards' formulation (Appendix A, PDF p.172, eq. A.7 modified): the flap is a structural DOF with the
spring k_beta and the command beta_c enters as the hinge moment k_beta beta_c (a generalized-force input).  The route
(config_edwards_route_lqr.txt) uses FLAAP's own formulation instead (flap driven by an actuator, no hinge-moment
reaction); both are reported.

"exact" below: the same section with the exact generalized Theodorsen function C(p) = K1(p) / (K0(p) + K1(p))
(p = s b / U, modified Bessel functions, analytic continuation off the imaginary axis), i.e. the "exact system" of
the source (Sec. III-A).  Its roots are found by Newton iteration on det D(s) = 0 from the RFA roots.  This is a
check of the transcription and of the Theodorsen matrices, not a FLAAP result.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.special import kv

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, ROOT)

from flaap.models.typical_section import (TypicalSection, theodorsen_flap_matrices, theodorsen_rfa,   # noqa: E402
                                          fit_theodorsen_lags, JONES)
from flaap.timedomain import AeroelasticSystem                                                         # noqa: E402
from flaap import control_synthesis as cs                                                              # noqa: E402

OUT = os.path.join(HERE, "..", "output", "edwards_api")

# ---------------------------------------------------------------- source data
# Table III-3 (PDF p.70, printed 50); c = 0.5 for the LQR example (text PDF p.154, printed 134)
W_A, W_H, W_B, MU = 100.0, 50.0, 300.0, 40.0
A_EA, C_HINGE, X_A, RA2, X_B, RB2 = -0.4, 0.5, 0.2, 0.25, 0.0125, 0.00625
B_SEMI, RHO = 1.0, 1.225                    # free scale: b = 1 m, rho = 1.225 -> m from mu; s in rad/s unchanged
M_W = MU * np.pi * RHO * B_SEMI ** 2
UB = 3.25                                   # U / (b w_alpha) of Table V-7
# Table V-7 (PDF p.154): x = [h alpha beta | hdot alphadot betadot], h / b positive down (Appendix A eq. A.2), u = C x
C_RATIONAL = np.array([2.901, -2.197, -0.09393, 0.04124, 0.007558, 0.0001064])
C_PADE6 = np.array([2.517, -2.519, -0.1076, 0.0450, 0.01168, 0.0005183])      # + 2 gains on Pade aero states
REF = {
    "open": {"bending": (6.420, 71.03), "torsion": (-28.68, 73.56), "flap": (-14.59, 339.9)},
    "exact_closed_rational": {"bending": (-4.975, 69.94), "torsion": (-28.68, 73.55), "flap": (-14.59, 339.9)},
    "pade_open": {"bending": (6.987, 71.01), "torsion": (-31.27, 72.82), "flap": (-14.53, 339.6)},
    "exact_closed_pade": {"bending": (-5.790, 71.48), "torsion": (-32.89, 69.45), "flap": (-13.85, 339.7)},
}
# Table III-2 (PDF p.70): c = 0.6, U / (b w_alpha) = 3.0, exact 3-DOF root after 5 iterations
REF_T32 = (-0.15479190, 70.314279)


def section(c=C_HINGE):
    return TypicalSection(b=B_SEMI, a=A_EA, c=c, m_W=M_W, m_T=M_W, x_alpha=X_A, x_beta=X_B, r_alpha2=RA2,
                          r_beta2=RB2, omega_h=W_H, omega_alpha=W_A, omega_beta=W_B, span=1.0, rho=RHO,
                          zeta=(0.0, 0.0, 0.0))


def plant(sec, U, lags):
    """FLAAP state space, Edwards' input: hinge moment k_beta * beta_c on the flap DOF (input 'force1')."""
    rfa = theodorsen_rfa(sec, lags=lags, gust=False)
    M, C, K = sec.matrices()
    sysm = AeroelasticSystem(M, K, rfa, C=C)
    f = np.array([[0.0], [0.0], [sec.K_beta * sec.span]])
    return sysm.state_space(U, RHO, gust=False, outputs=False, forces=f)


def T_matrix(n):
    """FLAAP coordinates [h up, alpha, beta] -> Edwards [h/b down, alpha, beta] for the 2n physical states."""
    d = np.array([-1.0 / B_SEMI, 1.0, 1.0])
    return np.diag(np.r_[d, d])


# ---------------------------------------------------------------- exact system
def theo_C(p):
    p = complex(p)
    return kv(1, p) / (kv(0, p) + kv(1, p))


def D_exact(sec, U, s):
    """Dynamic matrix M s^2 + C s + K - q Q(p) with the exact C(p), p = s b / U (FLAAP coordinates)."""
    b = sec.b
    Mh, Bh, Kh, R, S1, S2 = theodorsen_flap_matrices(b, sec.a, sec.c)
    p = s * b / U
    Qw = -2 * p * p * Mh - 2 * p * b * Bh - 2 * b * b * Kh + 4 * np.pi * b * theo_C(p) * np.outer(R, S1 + p * S2 / b)
    T = np.diag([-1.0, 1.0, 1.0])
    Q = sec.span * (T @ Qw @ T)
    M, C, K = sec.matrices()
    q = 0.5 * RHO * U * U
    return M * s * s + C * s + K - q * Q


def newton_root(fdet, s0, it=60):
    s = complex(s0)
    for _ in range(it):
        h = 1e-6 * max(1.0, abs(s))
        f0 = fdet(s)
        d = (fdet(s + h) - fdet(s - h)) / (2 * h)
        ds = f0 / d
        s -= ds
        if abs(ds) < 1e-11 * max(1.0, abs(s)):
            break
    return s


def law_edwards(gain_E):
    """u(s) = c(s) . eta_F for Edwards' u = C x (x in Edwards coordinates, h / b down)."""
    d = np.array([-1.0 / B_SEMI, 1.0, 1.0])            # x_E = d * x_F
    c1, c2 = gain_E[:3] * d, gain_E[3:] * d
    return lambda s: c1 + c2 * s


def law_flaap(K, P, U, b, beta):
    """u(s) = c(s) . eta_F for FLAAP's u = -K x with the lag states y_l = s eta / (s + beta_l U / b) (the Roger lag
    equations of flaap.timedomain, i.e. the augmented states rebuilt from the structural motion: source eq. 5.31)."""
    ns = 3
    k = K[0]
    kE, kEd = k[:ns], k[ns:2 * ns]
    nm = ns
    kl = [k[2 * ns + l * nm: 2 * ns + (l + 1) * nm] for l in range(len(beta))]
    return lambda s: -(kE + kEd * s + sum(kl[l] * s / (s + beta[l] * U / b) for l in range(len(beta))))


def exact_root(sec, U, s0, law=None):
    """Root of det(D(s) - B c(s)) near s0 (u = c(s) . eta, B = hinge-moment column k_beta on the flap DOF)."""
    Kb = sec.K_beta * sec.span
    Bv = np.array([0.0, 0.0, Kb])

    def fdet(s):
        G = np.zeros((3, 3)) if law is None else np.outer(Bv, law(s))
        return np.linalg.det(D_exact(sec, U, s) - G)
    return newton_root(fdet, s0)


def pick(lam, ref_im):
    """Upper-half-plane root closest in frequency to ref_im."""
    up = lam[lam.imag > 1.0]
    return up[np.argmin(np.abs(up.imag - ref_im))]


def fmt(z):
    return f"{z.real:+.4f} {z.imag:+.4f}i"


def main():
    os.makedirs(OUT, exist_ok=True)
    sec = section()
    U = UB * B_SEMI * W_A
    lag_sets = {"jones2": JONES, "fit4": fit_theodorsen_lags(4)}
    res = {"inputs": {"U_over_b_w_alpha": UB, "U": U, "b": B_SEMI, "rho": RHO, "m_W": M_W, "c": C_HINGE},
           "models": {}}
    lines = []

    # exact open-loop roots (transcription check)
    ex_open = {}
    for nm, (re, im) in REF["open"].items():
        ex_open[nm] = exact_root(sec, U, complex(re, im))
    sec6 = section(0.6)
    ex_t32 = exact_root(sec6, 3.0 * B_SEMI * W_A, complex(*REF_T32))
    res["exact_open"] = {k: [v.real, v.imag] for k, v in ex_open.items()}
    res["exact_TableIII2_c06_U3"] = [ex_t32.real, ex_t32.imag]
    lines.append("exact (generalized Theodorsen) open-loop roots, c = 0.5, U/(b w_a) = 3.25:")
    for k, v in ex_open.items():
        lines.append(f"  {k:8s} {fmt(v)}   source {REF['open'][k]}")
    lines.append(f"exact root Table III-2 (c = 0.6, U/(b w_a) = 3.0): {fmt(ex_t32)}  source {REF_T32}")
    # Edwards' gains applied to the exact system (reproduces the source's 'exact closed loop')
    ex_cl_E = {k: exact_root(sec, U, complex(*REF['exact_closed_rational'][k]), law_edwards(C_RATIONAL))
               for k in REF["open"]}
    res["exact_closed_with_source_gains"] = {k: [v.real, v.imag] for k, v in ex_cl_E.items()}
    lines.append("exact system closed with the source's rational-model gains C (Table V-7 Case I):")
    for k, v in ex_cl_E.items():
        lines.append(f"  {k:8s} {fmt(v)}   source {REF['exact_closed_rational'][k]}")

    for lname, lags in lag_sets.items():
        P = plant(sec, U, lags)
        cmd = "force1"
        lam_o = np.linalg.eigvals(P.A)
        open_ = {k: pick(lam_o, REF["open"][k][1]) for k in REF["open"]}
        # zero-state weighting LQR: Q = 0, R = 1 (Table V-7: A = 0, B = 1)
        r = cs.lqr(P, np.zeros((P.n, P.n)), np.array([[1.0]]), control_inputs=[cmd])
        K = r.K
        lam_c = r.poles
        closed = {k: pick(lam_c, REF["open"][k][1]) for k in REF["open"]}
        # FLAAP gain on the physical states, in Edwards' coordinates and sign (u = C x)
        n6 = 6
        Cphys = -(K[0, :n6] @ np.linalg.inv(T_matrix(3)))
        # FLAAP's whole law (physical + lag-state gains, lag states rebuilt from the motion) on the exact system
        rfa = theodorsen_rfa(sec, lags=lags, gust=False)
        lawF = law_flaap(K, P, U, sec.b, rfa.beta)
        ex_cl_phys = {k: exact_root(sec, U, closed[k], lawF) for k in REF["open"]}
        # source gains applied to this FLAAP plant (physical states only; lag-state gains 0)
        Kfull = np.zeros((1, P.n))
        Kfull[0, :n6] = -(C_RATIONAL @ T_matrix(3))
        lam_sg = np.linalg.eigvals(P.A - P.B[:, [P.inputs.index(cmd)]] @ Kfull)
        src_on_flaap = {k: pick(lam_sg, REF["open"][k][1]) for k in REF["open"]}
        res["models"][lname] = {
            "lags": [list(map(float, l)) for l in (lags if not isinstance(lags, int) else [])],
            "n_states": int(P.n),
            "open": {k: [v.real, v.imag] for k, v in open_.items()},
            "lqr_closed": {k: [v.real, v.imag] for k, v in closed.items()},
            "lqr_gain_physical_edwards_coords": Cphys.tolist(),
            "lqr_gain_full": K[0].tolist(),
            "states": list(P.states),
            "exact_closed_with_flaap_law": {k: [v.real, v.imag] for k, v in ex_cl_phys.items()},
            "flaap_plant_closed_with_source_gains": {k: [v.real, v.imag] for k, v in src_on_flaap.items()},
        }
        lines.append(f"--- FLAAP RFA plant, lags {lname} ({P.n} states)")
        for k in REF["open"]:
            lines.append(f"  open   {k:8s} {fmt(open_[k])}   source {REF['open'][k]}")
        for k in REF["open"]:
            lines.append(f"  LQR    {k:8s} {fmt(closed[k])}")
        lines.append("  LQR gain on [h/b(down) alpha beta | hdot alphadot betadot] (u = C x): "
                     + ", ".join(f"{g:.5g}" for g in Cphys))
        lines.append("  source gain (rational model)                                        : "
                     + ", ".join(f"{g:.5g}" for g in C_RATIONAL))
        for k in REF["open"]:
            lines.append(f"  exact system + FLAAP law (eq. 5.31) {k:8s} {fmt(ex_cl_phys[k])}   "
                         f"dist to LQR pole {abs(ex_cl_phys[k] - closed[k]):.3f}")
        for k in REF["open"]:
            lines.append(f"  FLAAP plant + source gain C        {k:8s} {fmt(src_on_flaap[k])}   "
                         f"source exact closed {REF['exact_closed_rational'][k]}")

    with open(os.path.join(OUT, "edwards_api.json"), "w", encoding="utf8") as f:
        json.dump(res, f, indent=1)
    with open(os.path.join(OUT, "edwards_api.log"), "w", encoding="utf8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
