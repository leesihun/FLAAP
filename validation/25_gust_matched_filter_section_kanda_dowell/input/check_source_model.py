"""Independent re-computation of the Kanda & Dowell (JAXA-RR-04-012) typical-section model, outside FLAAP.

CONSISTENCY CHECK, not a validation: it solves the equations printed in the report with the report's inputs, to see
(1) that the inputs read from the PDF reproduce the printed results (MFT 0.0167 m, 1-cos 0.0123 m, +36 %), and
(2) which normalisation of the gust filter the printed numbers follow.
Model: 3-DOF section (h, alpha, beta), Theodorsen forces eq (20)-(23) with the coefficients T1..T13 of the appendix,
Wagner / Kussner functions by the R.T. Jones approximations eq (26), (29), gust forces eq (30), (31), (35), von Karman
filter eq (37).  Equation and page numbers are those of the report (printed page = PDF page - 1).

usage: python -X utf8 check_source_model.py [out.txt]
"""
import sys
import numpy as np

# ---- inputs, report p.6 (PDF p.7) sec 4.1 ----
b, e, a = 1.143, 0.0, 0.5
m = 35.21
Ia, Ib = b * b * m / 3, b * b * m / 48
Sa, Sb = 0.0, b * m / 16
wh, wa = 29.09, 80.00
rho, L, sig, U = 1.2256, 762.0, 1.0, 28.6
n_cos = 1.1                                   # sec 4.2, p.6-7 (Fig 5)


def tcoef(a, e):
    ac, rt = np.arccos(a), np.sqrt(1 - a * a)
    T = {}
    T[1] = -(1 / 3) * rt * (2 + a * a) + a * ac
    T[3] = (1 / 8 + a * a) * ac ** 2 + 0.25 * a * rt * ac * (7 + 2 * a * a) - (1 / 8) * (1 - a * a) * (5 * a * a + 4)
    T[4] = -ac + a * rt
    T[5] = -(1 - a * a) - ac ** 2 + 2 * a * rt * ac
    T[7] = -(1 / 8 + a * a) * ac + (1 / 8) * a * rt * (7 + 2 * a * a)
    T[8] = -(1 / 3) * rt * (2 * a * a + 1) + a * ac
    T[9] = 0.5 * ((1 / 3) * rt ** 3 + a * T[4])
    T[10] = rt + ac
    T[11] = ac * (1 - 2 * a) + rt * (2 - a)
    T[12] = rt * (2 + a) - ac * (2 * a + 1)
    T[13] = 0.5 * (-T[7] - (a - e) * T[1])
    return T


T = tcoef(a, e)


def set_t3_first_term_sign(sign):
    """T3 as printed in the appendix has +(1/8 + a^2)(arccos a)^2 as first term (sign = +1).  With sign = -1 (the usual Theodorsen
    coefficient) the flap added inertia rho b^4 T3 / pi has the physical sign and size: for a = 0.5 it is -0.0532 -> 0.0354 kg m^2/m,
    equal to the value of an independent thin-airfoil potential-flow calculation (see README); the printed value 0.769 gives 0.512 of
    the wrong sign."""
    ac, rt = np.arccos(a), np.sqrt(1 - a * a)
    T[3] = sign * (1 / 8 + a * a) * ac ** 2 + 0.25 * a * rt * ac * (7 + 2 * a * a) - (1 / 8) * (1 - a * a) * (5 * a * a + 4)


GUST_M_SIGN = 1.0      # eq (31) as printed: M_alpha^G = +(1/2 + e) b L^G (sensitivity switch)
T3_SIGN = 1.0          # eq (22) as printed (sensitivity switch)
pi = np.pi


def phibar(p):       # Wagner, eq (26)
    return 1 / p - 0.165 / (p + 0.0455) - 0.335 / (p + 0.300)


def psibar(p):       # Kussner, eq (29)
    return 1 / p - 0.5 / (p + 0.13) - 0.5 / (p + 1.0)


def exact_functions(k):
    """Theodorsen C(k) and the gust function S(k) exp(-i k) (Sears function referred to the leading edge) exactly."""
    from scipy.special import hankel2, jv
    H1, H0 = hankel2(1, k), hankel2(0, k)
    C = H1 / (H1 + 1j * H0)
    S = C * (jv(0, k) - 1j * jv(1, k)) + 1j * jv(1, k)
    return C, S * np.exp(-1j * k)


def matrices(wb, dof=3, exact=False, aero_only=False):
    """Frequency response h(w)/w_G and the 3-vector h, alpha, beta per unit gust (w_G at the leading edge).
    exact: Theodorsen and Sears functions instead of the Jones approximations of the report (same equations otherwise).
    aero_only: return (Fa, f) = aerodynamic force matrix (per unit h, alpha, beta) and the gust force vector."""
    def H(w):
        p = 1j * w * b / U                       # nondimensional Laplace variable (k = w b / U)
        D = 1j * w                               # d/dt
        C = p * phibar(p)                        # Theodorsen function by the Jones approximation
        PS = p * psibar(p)
        if exact:
            C, PS = exact_functions(w * b / U)
        # w_0.75c per unit of (h, alpha, beta), eq (23)
        w75 = np.array([D, U + b * (0.5 - e) * D, (1 / pi) * T[10] * U + (1 / (2 * pi)) * b * T[11] * D])
        # lift L^M = -pi rho b^2 (...) - 2 pi rho b U C w75, eq (20)
        Lh = -pi * rho * b * b * (D * D)
        La = -pi * rho * b * b * (U * D - b * e * D * D)
        Lb = -pi * rho * b * b * (-(U * T[4] / pi) * D - (T[1] * b / pi) * D * D)
        Lv = np.array([Lh, La, Lb]) - 2 * pi * rho * b * U * C * w75
        # M_alpha^M, eq (21)
        Mah = -rho * b * b * (-pi * b * e * D * D)
        Maa = -rho * b * b * (pi * (0.5 - e) * U * b * D + pi * (1 / 8 + e * e) * b * b * D * D)
        Mab = -rho * b * b * ((T[4] + T[10]) * U * U + (T[1] - T[8] - (a - e) * T[4] + 0.5 * T[11]) * U * b * D
                              - (T[7] + (a - e) * T[1]) * b * b * D * D)
        Mav = np.array([Mah, Maa, Mab]) + 2 * pi * rho * b * b * U * (0.5 + e) * C * w75
        # M_beta^M, eq (22)
        Mbh = -rho * b * b * (-T[1] * b * D * D)
        Mba = -rho * b * b * ((-2 * T[9] - T[1] + T[4] * (-0.5 + e)) * b * U * D + 2 * T[13] * b * b * D * D)
        Mbb = -rho * b * b * ((1 / pi) * (T[5] - T[4] * T[10]) * U * U - (1 / (2 * pi)) * T[4] * T[11] * b * U * D
                              - T3_SIGN * (1 / pi) * T[3] * b * b * D * D)
        Mbv = np.array([Mbh, Mba, Mbb]) - rho * T[12] * b * b * U * C * w75
        # structure, eq (19)
        Mm = np.array([[m, Sa, Sb], [Sa, Ia, Ib + b * (a - e) * Sb], [Sb, Ib + b * (a - e) * Sb, Ib]])
        Kk = np.diag([m * wh ** 2, Ia * wa ** 2, Ib * wb ** 2])
        Fa = np.vstack([Lv, Mav, Mbv])
        A = Mm * (D * D) + Kk - Fa
        # gust forces: eq (30), (31), (35); w_G = gust at the leading edge, unit amplitude
        Lg = 2 * pi * rho * b * U * PS
        f = np.array([Lg, GUST_M_SIGN * (0.5 + e) * b * Lg, rho * T[12] * b * b * U * C])
        if aero_only:
            return Fa, f
        if dof == 2:                             # flap locked, beta = 0 (omega_beta -> infinity), p.4 text
            return np.linalg.solve(A[:2, :2], f[:2])
        return np.linalg.solve(A, f)
    return H


def vk_filter(w, scale):
    s = 1j * w
    Ls = L / U
    return sig * np.sqrt(scale * L / (pi * U)) * (1 + 2.618 * Ls * s) * (1 + 0.1298 * Ls * s) / (
        (1 + 2.083 * Ls * s) * (1 + 0.823 * Ls * s) * (1 + 0.0898 * Ls * s))


def vk_psd_one_sided(w):                         # one-sided PSD of unit variance per rad/s (FLAAP convention), eq (36) x 2
    x = 1.339 * w * L / U
    return sig ** 2 * (L / (pi * U)) * (1 + (8 / 3) * x * x) / (1 + x * x) ** (11 / 6)


def literal_filter(kap):
    """The report's filter eq (37) with s = b p / U as printed (eq 38), p = i kappa the Laplace variable of tau = U t / b, gain
    sqrt(L / (pi U)) as printed.  kappa = reduced frequency omega b / U."""
    s_ = 1j * kap * b / U
    Ls = L / U
    return sig * np.sqrt(L / (pi * U)) * (1 + 2.618 * Ls * s_) * (1 + 0.1298 * Ls * s_) / (
        (1 + 2.083 * Ls * s_) * (1 + 0.823 * Ls * s_) * (1 + 0.0898 * Ls * s_))


def literal_reading(wb, dof=3, out=print, label=""):
    """MFT of the report with its filter read literally, all in the nondimensional time tau (eq 8: unit norm of the matched
    excitation waveform in tau).  Returns sigma_h, critical gust profile (peak, min), matched excitation peak, 1-cos results."""
    Hf = matrices(wb, dof)
    kap = np.concatenate([[0.0], np.logspace(-8, 3, 60000)])
    w = kap * U / b
    Hh = np.array([Hf(x)[0] if x > 0 else Hf(1e-9)[0] for x in w])
    G = literal_filter(kap)
    K = np.sqrt(2 * np.trapezoid(np.abs(Hh * G) ** 2, kap) / (2 * pi))                 # sigma_hy = h_max, eq (7)-(10)
    W = np.abs(G) ** 2 * np.conj(Hh) / K                                                 # critical gust profile, eq (13), t0 = 0
    X = np.conj(Hh * G) / K                                                              # matched excitation waveform, eq (5a)
    tt = np.linspace(-120, 10, 2601)
    wc = np.array([np.trapezoid(np.real(W * np.exp(1j * kap * t)), kap) / pi for t in tt])
    xc = np.array([np.trapezoid(np.real(X * np.exp(1j * kap * t)), kap) / pi for t in tt])
    Ew = 2 * np.trapezoid(np.abs(G * X) ** 2, kap) / (2 * pi)                            # int w_g^2 dtau of the critical gust profile
    # 1-cos gusts of the same sigma (eq 45-47): peak velocity w^ = sqrt(Ew / (3n/2)); response by FFT in tau
    dt, N = 0.01, 2 ** 16
    kk = 2 * pi * np.fft.rfftfreq(N, dt)
    Hk = np.array([Hf(x * U / b)[0] if x > 0 else Hf(1e-9)[0] for x in kk])
    tau = np.arange(N) * dt
    res = {}
    for nn in (0.2, 0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6, 2.0, 3.0, 5.0, 10.0):
        wg = np.where(tau <= 4 * nn, 0.5 * (1 - np.cos(pi * tau / (2 * nn))), 0.0)
        hmax = float(np.max(np.abs(np.fft.irfft(np.fft.rfft(wg) * Hk, N))))
        res[nn] = (hmax * np.sqrt(Ew / (1.5 * nn)), np.sqrt(Ew / (1.5 * nn)))
    nbest = max(res, key=lambda n_: res[n_][0])
    out(f"\n## literal reading, {dof} DOF, omega_beta = {wb:g} rad/s {label}")
    out(f"  sigma_hy = MFT max plunge                          : {K:.6f} m   energy m wh^2 h^2/2 = {0.5 * m * wh ** 2 * K ** 2:.3f} N m")
    out(f"  critical gust profile: peak {wc.max():.3f} m/s, minimum {wc.min():.3f} m/s (largest peak at tau = {-tt[np.argmax(wc)]:.1f} before the response peak)")
    out(f"  matched excitation waveform peak                   : {xc.max():.3f}")
    out(f"  1-cos n = {n_cos}: peak velocity {res[n_cos][1]:.3f} m/s, max plunge {res[n_cos][0]:.6f} m = {res[n_cos][0] / K:.4f} of MFT, energy {0.5 * m * wh ** 2 * res[n_cos][0] ** 2:.3f} N m")
    out(f"  1-cos best of the sweep: n = {nbest}, max plunge {res[nbest][0]:.6f} m")
    return dict(K=K, wcmax=float(wc.max()), wcmin=float(wc.min()), xmax=float(xc.max()), onecos=res[n_cos], nbest=nbest, Ew=float(Ew))


def flaap_like(wb, dof, exact, L_, sig_):
    """Peak of the worst gust = rms of the plunge in von Karman turbulence of scale L_ and intensity sig_ (one-sided PSD of
    unit variance, the definition of FLAAP's matched filter: peak = U_sigma A_bar)."""
    Hf = matrices(wb, dof, exact)
    w = np.concatenate([[0.0], np.logspace(-5, 4.2, 40000)])
    Hh = np.array([Hf(x)[0] if x > 0 else Hf(1e-7)[0] for x in w])
    x = 1.339 * w * L_ / U
    phi1 = sig_ ** 2 * (L_ / (pi * U)) * (1 + (8 / 3) * x * x) / (1 + x * x) ** (11 / 6)
    return float(np.sqrt(np.trapz(np.abs(Hh) ** 2 * phi1, w)))


def main(out=print):
    out("# Kanda & Dowell 2004 typical section, equations of the report solved outside FLAAP (consistency check, not validation)")
    out(f"# b {b}  a {a}  e {e}  m {m}  Ia {Ia:.4f}  Ib {Ib:.4f}  Sb {Sb:.4f}  wh {wh}  wa {wa}  rho {rho}  L {L}  U {U}")
    out(f"# mass ratio m/(pi rho b^2) = {m / (pi * rho * b * b):.3f}   T1..T13 (a = {a}, e = {e}): "
        + ", ".join(f"T{k} {v:.5f}" for k, v in T.items()))
    out("# printed results (report p.7, sec 4.3, Fig 6): MFT 0.0167 m;  critical gust profile peak 1.55 / minimum -0.75 m/s (read from Fig 6a);")
    out("#   matched excitation waveform peak 0.55 (Fig 6a);  1-cos n = 1.1: peak 2.1 m/s (Fig 6b), max plunge 0.0123 m;  MFT about 36 % larger")
    for wb in (60.0, 120.0):
        literal_reading(wb, 3, out)
    literal_reading(60.0, 2, out, "(flap locked)")
    Leff, seff = L * b * b / U ** 2, np.sqrt(U / (pi * b))
    out("\n## the literal reading is a von Karman filter of scale length L b^2/U^2 and intensity sqrt(U/(pi b)); the peak of the worst gust")
    out(f"##   in FLAAP's definition (peak = U_sigma A_bar) is then the rms plunge for L = {Leff:.5f} m, sigma = {seff:.5f} m/s:")
    for ex in (False, True):
        for dof, wb in ((3, 60.0), (2, 60.0)):
            v1 = flaap_like(wb, dof, ex, Leff, seff)
            v2 = flaap_like(wb, dof, ex, L, sig)
            out(f"  {'exact Theodorsen / Sears' if ex else 'Jones approximations (report)':30s} {dof} DOF wb {wb:g}:  filter read literally {v1:.6f} m   |  L = 762 m, sigma_g = 1 m/s as printed {v2:.6f} m")
    out("\n## sensitivity of the 3-DOF, 60 rad/s peak (filter read literally) to two details of the printed equations:")
    out("##   T3 first-term sign (+ as printed / - physical flap added inertia) and sign of the gust pitching moment M_alpha^G, eq (31)")
    global GUST_M_SIGN
    for t3s, t3n in ((1, "T3 as printed (0.769)"), (-1, "T3 first term negative (-0.053)")):
        for gm, gn in ((1.0, "eq (31) as printed (+)"), (-1.0, "lift at the quarter chord, physical sign (-)")):
            set_t3_first_term_sign(t3s)
            GUST_M_SIGN = gm
            out(f"  {t3n:34s} {gn:46s} Jones {flaap_like(60.0, 3, False, Leff, seff):.6f} m   exact functions {flaap_like(60.0, 3, True, Leff, seff):.6f} m")
    set_t3_first_term_sign(1)
    GUST_M_SIGN = 1.0


if __name__ == "__main__":
    fh = open(sys.argv[1], "w", encoding="utf-8") if len(sys.argv) > 1 else None

    def out(s):
        print(s)
        if fh:
            fh.write(s + "\n")
    main(out)
    if fh:
        fh.close()
