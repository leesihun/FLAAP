"""Collect the q_D of the case-52 runs and compare with TN 1680 Table I (report p. 22, PDF p. 24).
Writes output/compare_divergence.csv and output/figures/compare_divergence.png.
python validation/52_divergence_static_tn1680/analyse_case.py"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import build_inputs as B
from flaap.io.results_txt import read_result

OUT = HERE / "output"
PSF = 47.88026
# Table I "calculated" columns (strip theory of the report; NOT FLAAP): S1/S2 one column, S3 Root A / Root B
CALC = {1: [80.7, 40.9, 27.0, 26.2, 31.1, 39.7], 2: [73.8, 37.4, 24.7, 23.8, 32.0, 50.5],
        3: [(74.0, 74.8), (38.3, 40.8), (26.5, 30.3), (25.3, 32.8), (33.7, 53.1), (79.3, 232.4)]}
VARIANTS = {1: ("beam", "plate"), 2: ("beam", "plate"), 3: ("rootA", "rootB", "wall", "part5")}


def qd(variant, ser, lam):
    f = OUT / f"{variant}_s{ser}_L{lam:05.1f}" / "results.txt"
    if not f.exists():
        return None
    v = read_result(str(f))["summary"].get("q_divergence")
    if v in (None, "none"):
        return None
    return float(v) / PSF


def main():
    rows = []
    for ser in (1, 2, 3):
        for i, lam in enumerate(B.POINTS[ser]):
            r = dict(series=ser, lambda_deg=lam, exp_psf=B.EXP[ser][i])
            c = CALC[ser][i]
            if ser == 3:
                r["report_rootA"], r["report_rootB"] = c
            else:
                r["report_strip"] = c
            for v in VARIANTS[ser]:
                q = qd(v, ser, lam)
                r[f"flaap_{v}"] = q if q is not None else ""
                r[f"diff_{v}_pct"] = 100 * (q - r["exp_psf"]) / r["exp_psf"] if q is not None else ""
            rows.append(r)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(OUT / "compare_divergence.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    for r in rows:
        print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    figure(rows)


def figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, ser in zip(axs, (1, 2, 3)):
        rs = [r for r in rows if r["series"] == ser]
        lam = [r["lambda_deg"] for r in rs]
        ax.plot(lam, [r["exp_psf"] for r in rs], "ko-", label="experiment (Table I)")
        for v in VARIANTS[ser]:
            xs = [r["lambda_deg"] for r in rs if r.get(f"flaap_{v}") != ""]
            ys = [r[f"flaap_{v}"] for r in rs if r.get(f"flaap_{v}") != ""]
            ax.plot(xs, ys, "s--", label=f"FLAAP {v}")
        if ser == 3:
            ax.plot(lam, [r["report_rootA"] for r in rs], "x:", c="gray", label="report calc. Root A")
        else:
            ax.plot(lam, [r["report_strip"] for r in rs], "x:", c="gray", label="report strip theory")
        ax.set_yscale("log" if ser == 3 else "linear")
        ax.set_xlabel("forward sweep -Lambda [deg]")
        ax.set_ylabel("q_D [psf]")
        ax.set_title(f"Series {ser}")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    OUT.joinpath("figures").mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "compare_divergence.png", dpi=130)


if __name__ == "__main__":
    main()
