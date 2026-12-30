"""Tang & Dowell 2016, section 3.1: Table 4 -> FLAAP 'section' plant parameters.  Every number comes from Table 4 (p. 12)
except the choices listed in ADAPTER.txt.  Import this module (python -I scripts/tang_params.py prints the derived values)."""
import numpy as np

# ---- Table 4 (p. 12 of aerospace-03-00012.pdf; per unit span unless noted) ----
b = 0.127            # semi-chord [m]
a = -0.5             # elastic axis / b from mid-chord
c = 0.5              # hinge line / b from mid-chord
M_WING_AILERON = 1.73   # "Mass/length of wing-aileron" [kg/m]  -> m_W (pitching mass per span), assumption A1
M_TOTAL = 3.625         # "Total mass per span, Mh" [kg/m]  as printed (components give 3.525, assumption A2)
S_ALPHA = 0.0726     # [kg]
S_BETA = 0.00393     # [kg]
I_ALPHA = 0.0185     # [kg m]
I_BETA = 0.00025     # [kg m]
K_ALPHA = 46.88      # [N]  (kg m/s^2 per span)
K_BETA = 2.586       # [N]
K_H = 2755.4         # [N/m per m]
ZETA = (0.0033, 0.0175, 0.032)   # (zeta_h, zeta_alpha, zeta_beta)
DELTA_DEG = 2.12     # freeplay half gap, p. 11 ("2 x delta = 2 x 2.12 deg")


def flaap_keys(m_total=M_TOTAL):
    mW = M_WING_AILERON
    d = {
        "section_b": b, "section_a": a, "section_c": c,
        "section_mass": mW, "section_total_mass": m_total, "section_span": 1.0,
        "section_x_alpha": S_ALPHA / (mW * b),
        "section_x_beta": S_BETA / (mW * b),
        "section_r_alpha2": I_ALPHA / (mW * b * b),
        "section_r_beta2": I_BETA / (mW * b * b),
        # FLAAP defines K_h = m_W w_h^2, K_a = I_a w_a^2, K_b = I_b w_b^2
        "section_f_h": np.sqrt(K_H / mW) / (2 * np.pi),
        "section_f_alpha": np.sqrt(K_ALPHA / I_ALPHA) / (2 * np.pi),
        "section_f_beta": np.sqrt(K_BETA / I_BETA) / (2 * np.pi),
        "section_zeta": ZETA,
    }
    return d


def section(m_total=M_TOTAL, **over):
    from flaap.models.typical_section import vasconcellos2016
    k = flaap_keys(m_total)
    kw = dict(b=k["section_b"], a=k["section_a"], c=k["section_c"], m_W=M_WING_AILERON, m_T=m_total,
              x_alpha=k["section_x_alpha"], x_beta=k["section_x_beta"], r_alpha2=k["section_r_alpha2"],
              r_beta2=k["section_r_beta2"], omega_h=2 * np.pi * k["section_f_h"],
              omega_alpha=2 * np.pi * k["section_f_alpha"], omega_beta=2 * np.pi * k["section_f_beta"],
              span=1.0, zeta=ZETA)
    kw.update(over)
    return vasconcellos2016(**kw)


if __name__ == "__main__":
    for k, v in flaap_keys().items():
        print(k, v)
