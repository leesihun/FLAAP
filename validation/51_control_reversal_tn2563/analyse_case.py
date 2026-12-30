"""Compare the FLAAP runs of case 51 with the digitised TN 2563 data.  Writes output/compare_*.csv and
output/figures/*.png.   python validation/51_control_reversal_tn2563/analyse_case.py"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import tn2563 as T
from flaap.io.results_txt import read_result

OUT = HERE / "output"
PSF = T.PSF

# Theory numbers printed in the report (not measurements): NACA TN 2563 PDF pp. 12-16 (printed pp. 11-15)
PEARSON_CL0 = {"0.2": 0.00229, "0.4": 0.00475, "0.6": 0.00712, "0.8": 0.00863, "0.95": 0.0094}        # Cl/deg at q = 0, ref. 4
PEARSON_HELIX0 = {"0.2": 0.0047, "0.4": 0.0098, "0.6": 0.0147, "0.8": 0.0178, "0.95": 0.0195}          # pb/2V per deg, ref. 4
COLE_CL_STRAIGHT = {"0.2": {0: 0.00214, 27.7: 0.00135, 41.5: 0.00062, 55.4: -0.00083},
                    "0.4": {0: 0.00487, 27.7: 0.00313, 41.5: 0.00144, 55.4: -0.00184},
                    "0.6": {0: 0.00725, 27.7: 0.00473, 41.5: 0.00237, 55.4: -0.00232}}
COLE_CL_SWEPT = {"0.2": {0: 0.00136, 23.64: 0.000177, 40: 0.00001, 47.28: -0.000035, 70.92: -0.000098},
                 "0.4": {0: 0.00342, 23.64: 0.000925, 40: 0.00051, 47.28: 0.00037, 70.92: 0.000105},
                 "0.6": {0: 0.00538, 23.64: 0.0019, 40: 0.00124, 47.28: 0.00104, 70.92: 0.00058}}
REPORTED_REVERSAL_MPH = {("straight", "0.2"): 136.0, ("straight", "0.4"): 140.0, ("swept", "0.2"): 125.0}
RHO_STD = 0.002378           # slug/ft^3: the report states no density; sea-level standard assumed
MPH_FPS = 1.46667


def load_ref():
    rows = list(csv.DictReader(open(HERE / "input" / "reference_digitised_experiment.csv", newline="")))
    out = {}
    for r in rows:
        out.setdefault((r["wing"], r["quantity"], r["aileron"]), []).append((float(r["q_psf"]), float(r["value"]), float(r["reading_unc"])))
    return {k: sorted(v) for k, v in out.items()}


def control_run(wing, ail, tag=None):
    d = OUT / (f"sens_{tag}_control_{wing}_{ail}" if tag else f"control_{wing}_{ail}")
    if not (d / "results.txt").exists():
        return None
    r = read_result(str(d / "results.txt"))["summary"]
    c = read_result(str(d / "curves_control_effectiveness.txt"))
    V = np.array(c["x"], float)
    eff = np.array(list(c["curves"].values())[0], float)
    rho = float(r["density"])
    qs = 0.5 * rho * V ** 2 / PSF
    resp = r["response"]
    q_resp = 0.5 * rho * float(resp["velocity"]) ** 2
    cl_rigid = 2.0 * abs(float(resp["roll_rigid"])) / (q_resp * T.SREF_M2 * T.BREF_M)       # per deg, both wings
    ok = np.isfinite(eff)
    return dict(q=qs[ok], eff=eff[ok], cl_rigid=cl_rigid,
                qR=None if r.get("q_reversal") in (None, "none") else float(r["q_reversal"]) / PSF,
                qD=None if (r.get("q_divergence") in (None, "none") or float(r["q_divergence"]) > 1e7) else float(r["q_divergence"]) / PSF)


def deriv_run(wing, ail, tag=None):
    d = OUT / (f"sens_{tag}_derivatives_{wing}_{ail}" if tag else f"derivatives_{wing}_{ail}")
    if not (d / "derivatives.txt").exists():
        return None
    r = read_result(str(d / "derivatives.txt"))
    sw = r["sweep"]
    q, clp, cld, clp_r, cld_r = [], [], [], [], []
    by = {}
    for row in sw:
        if row["coefficient"] != "Cl" or row["variable"] not in ("roll_rate", "aileron"):
            continue
        by.setdefault(row["velocity"], {})[row["variable"]] = row
    for v in sorted(by):
        if len(by[v]) < 2:
            continue
        q.append(by[v]["roll_rate"]["q"] / PSF)
        clp.append(by[v]["roll_rate"]["restrained"])
        clp_r.append(by[v]["roll_rate"]["rigid"])
        cld.append(by[v]["aileron"]["restrained"])
        cld_r.append(by[v]["aileron"]["rigid"])
        ok = by[v]["roll_rate"]["restrained_valid"]
    return dict(q=np.array(q), clp=np.array(clp), cld=np.array(cld), clp_rigid=np.array(clp_r), cld_rigid=np.array(cld_r))


def interp(x, xs, ys):
    return float(np.interp(x, xs, ys))


def extrapolate0(pts):
    """Quadratic extrapolation of the measured points to q = 0 (only for >= 4 points)."""
    if len(pts) < 4:
        return None
    q = np.array([p[0] for p in pts])
    v = np.array([p[1] for p in pts])
    return float(np.polyval(np.polyfit(q, v, 2), 0.0))


def main():
    ref = load_ref()
    rows_c, rows_rev, rows_h, rows_d, rows_rig = [], [], [], [], []
    for wing, ails in (("straight", T.STRAIGHT_AILERONS), ("swept", T.SWEPT_AILERONS)):
        for ail in ails:
            cr = control_run(wing, ail)
            if cr is None:
                continue
            exp = ref.get((wing, "Cl_per_deg", ail), [])
            ex0 = extrapolate0(exp)
            fl = lambda q: interp(q, cr["q"], cr["eff"]) * cr["cl_rigid"]
            for q, v, u in exp:
                f = fl(q)
                rows_c.append(dict(wing=wing, aileron=ail, q_psf=q, exp=v, exp_unc=u, flaap=f, diff_pct=100 * (f - v) / v,
                                   flaap_ratio=interp(q, cr["q"], cr["eff"]),
                                   exp_ratio_to_extrap0=(v / ex0 if ex0 else ""),
                                   exp_ratio_to_pearson=(v / PEARSON_CL0[ail] if wing == "straight" else "")))
            rows_rig.append(dict(wing=wing, aileron=ail, flaap_rigid_cl_per_deg=cr["cl_rigid"],
                                 pearson_theory=(PEARSON_CL0[ail] if wing == "straight" else ""),
                                 diff_vs_pearson_pct=(100 * (cr["cl_rigid"] - PEARSON_CL0[ail]) / PEARSON_CL0[ail] if wing == "straight" else ""),
                                 cole_theory_q0=((COLE_CL_STRAIGHT if wing == "straight" else COLE_CL_SWEPT).get(ail, {}).get(0, "")),
                                 exp_extrapolated_q0=ex0 if ex0 else ""))
            mph = REPORTED_REVERSAL_MPH.get((wing, ail))
            q_rep = 0.5 * RHO_STD * (mph * MPH_FPS) ** 2 if mph else None
            rows_rev.append(dict(wing=wing, aileron=ail, flaap_qR_psf=cr["qR"] if cr["qR"] else "none (before divergence or out of sweep)",
                                 flaap_qD_psf=cr["qD"] if cr["qD"] else "none",
                                 reported_V_mph=mph if mph else "", reported_q_psf=q_rep if q_rep else "",
                                 diff_pct=(100 * (cr["qR"] - q_rep) / q_rep if (q_rep and cr["qR"]) else "")))
            dr = deriv_run(wing, ail)
            if dr is None:
                continue
            ph = lambda q: abs(interp(q, dr["q"], dr["cld"]) / interp(q, dr["q"], dr["clp"])) * np.pi / 180.0
            for q, v, u in ref.get((wing, "pb2V_per_deg", ail), []):
                f = ph(q)
                rows_h.append(dict(wing=wing, aileron=ail, q_psf=q, exp=v, exp_unc=u, flaap=f, diff_pct=100 * (f - v) / v))
            if ail == ("0.4"):
                for q, v, u in ref.get((wing, "Cl_p", "plain"), []):
                    f = interp(q, dr["q"], dr["clp"])
                    rows_d.append(dict(wing=wing, q_psf=q, exp=v, exp_unc=u, flaap_restrained=f, diff_pct=100 * (f - v) / v,
                                       flaap_rigid=float(dr["clp_rigid"][0])))
    for name, rows in (("compare_control.csv", rows_c), ("compare_reversal.csv", rows_rev), ("compare_helix.csv", rows_h),
                       ("compare_damping.csv", rows_d), ("compare_rigid.csv", rows_rig)):
        if rows:
            with open(OUT / name, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                for r in rows:
                    w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    figures(ref)
    print({n: len(r) for n, r in (("control", rows_c), ("rev", rows_rev), ("helix", rows_h), ("damp", rows_d), ("rigid", rows_rig))})


def figures(ref):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    (OUT / "figures").mkdir(exist_ok=True)
    cols = {"0.2": "C0", "0.4": "C1", "0.6": "C2", "0.8": "C3", "0.95": "C4", "0.2_inboard": "C5", "0.4_inboard": "C6"}
    for wing, ails in (("straight", T.STRAIGHT_AILERONS), ("swept", T.SWEPT_AILERONS)):
        fig, ax = plt.subplots(1, 4, figsize=(21, 4.8))
        for ail in ails:
            c = cols[ail]
            cr = control_run(wing, ail)
            if cr is None:
                continue
            m = cr["q"] <= 70
            ax[0].plot(cr["q"][m], cr["eff"][m] * cr["cl_rigid"], "-", color=c, label=f"FLAAP {ail}")
            ex = ref.get((wing, "Cl_per_deg", ail), [])
            ax[0].plot([p[0] for p in ex], [p[1] for p in ex], "o", color=c, mfc="none")
            ax[1].plot(cr["q"][m], cr["eff"][m], "-", color=c, label=ail)
            ex0 = extrapolate0(ex)
            if ex0:
                ax[1].plot([p[0] for p in ex], [p[1] / ex0 for p in ex], "o", color=c, mfc="none")
            dr = deriv_run(wing, ail)
            if dr is not None:
                qq = np.linspace(dr["q"].min(), dr["q"].max(), 80)
                ph = np.abs(np.interp(qq, dr["q"], dr["cld"]) / np.interp(qq, dr["q"], dr["clp"])) * np.pi / 180
                ax[2].plot(qq, ph, "-", color=c)
                ex = ref.get((wing, "pb2V_per_deg", ail), [])
                ax[2].plot([p[0] for p in ex], [p[1] for p in ex], "s", color=c, mfc="none")
                if ail == "0.4":
                    ax[3].plot(dr["q"], dr["clp"], "-", color=c, label="FLAAP restrained")
                    ax[3].plot(dr["q"], dr["clp_rigid"], "--", color=c, label="FLAAP rigid")
                    ex = ref.get((wing, "Cl_p", "plain"), [])
                    ax[3].plot([p[0] for p in ex], [p[1] for p in ex], "o", color="k", mfc="none", label="TN 2563 Fig. 22")
        ax[0].set(xlabel="q [psf]", ylabel="Cl per deg aileron", title=f"{wing} wing: rolling moment (wing held)")
        ax[1].set(xlabel="q [psf]", ylabel="Cl(q) / Cl(0)", title="effectiveness ratio (markers: exp / extrapolated q=0)", ylim=(-0.3, 1.2))
        ax[2].set(xlabel="q [psf]", ylabel="pb/2V per deg aileron", title="steady helix angle = -Cl_delta/Cl_p")
        ax[3].set(xlabel="q [psf]", ylabel="Cl_p", title="roll damping (0.4-span case)")
        for a in ax:
            a.grid(alpha=0.3)
        ax[0].set_xlim(0, 60)
        ax[1].set_xlim(0, 60)
        ax[2].set_xlim(0, 60)
        ax[3].set_xlim(0, 60)
        ax[0].legend(fontsize=7)
        ax[3].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(OUT / "figures" / f"compare_{wing}.png", dpi=110)
        plt.close(fig)


if __name__ == "__main__":
    main()
