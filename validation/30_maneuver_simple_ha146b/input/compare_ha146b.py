"""MSC Nastran HA146B (transient roll of the BAH wing due to an aileron pulse) against FLAAP (maneuver / command).

Run first:  python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha146b_roll.txt
then:       python -X utf8 validation/30_maneuver_simple_ha146b/input/compare_ha146b.py   -> output/ha146b_compare.txt
Nastran: R1 of GRID 11 (positive = right wing down); FLAAP: bank angle phi (positive = right wing up) -> phi = -R1.  The Nastran
Fourier solution is not at rest at t = 0, so R1(t) - R1(0.2 s) (the aileron starts at DELAY 0.2 s) is compared."""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result                 # noqa: E402

OUT = HERE.parent / "output"


def table():
    rows, on = [], False
    for ln in (HERE / "reference_msc_nastran_ha146b.txt").read_text().splitlines():
        if ln.startswith("table"):
            on = True
        elif ln.startswith("end"):
            on = False
        elif on and not ln.strip().startswith("t_s"):
            rows.append([float(x) for x in ln.split()])
    return np.array(rows)


def main():
    n = table()
    tn, Rn = n[:, 0], n[:, 1]
    r = read_result(OUT / "ha146b_roll" / "timehist_maneuver.txt")
    t, S = np.asarray(r["t"]), r["series"]
    phi = -np.asarray(S["phi [deg]"]) * np.pi / 180
    d = Rn - np.interp(0.2, tn, Rn)
    pf = np.interp(tn, t, phi)
    m = tn >= 0.2
    L = ["% FLAAP vs MSC Nastran HA146B: bank angle increment R1(t) - R1(0.2 s) [rad]", "    t [s]   Nastran    FLAAP   difference"]
    for tt in (0.3, 0.4, 0.6, 0.8, 1.0, 1.1, 1.2):
        i = int(np.argmin(abs(tn - tt)))
        L.append(f"    {tn[i]:5.2f}  {d[i]:9.5f} {pf[i]:9.5f}  {100 * (pf[i] / d[i] - 1):+7.2f} %")
    L.append(f"    RMS of the difference over 0.2 .. 1.2 s: {100 * np.sqrt(np.mean((pf - d)[m] ** 2)) / abs(d).max():.2f} % of max |R1 increment| (max abs difference {100 * abs((pf - d)[m]).max() / abs(d).max():.2f} %)")
    i1, i2 = int(np.argmin(abs(tn - 1.18))), int(np.argmin(abs(tn - 1.2)))
    pn = (Rn[i2] - Rn[i1]) / (tn[i2] - tn[i1])
    pF = (np.interp(1.2, t, phi) - np.interp(1.18, t, phi)) / 0.02
    k = 1000.0 / (2 * 8360.0)
    L.append("roll rate over 1.18 .. 1.20 s [rad/s]: Nastran %.4f (guide text 3.30), FLAAP %.4f (%+.2f %%)" % (pn, pF, 100 * (pF / pn - 1)))
    i0 = int(np.argmin(abs(tn - 1.0)))
    pn2 = (Rn[i2] - Rn[i0]) / (tn[i2] - tn[i0]); pF2 = (np.interp(1.2, t, phi) - np.interp(1.0, t, phi)) / 0.2
    L.append("roll rate over 1.00 .. 1.20 s [rad/s]: Nastran %.4f, FLAAP %.4f (%+.2f %%)" % (pn2, pF2, 100 * (pF2 / pn2 - 1)))
    L.append("pb/2Va (b = 1000 in as in the guide: p x 1000 / (2 x 8360)): guide 0.197; Nastran samples %.4f; FLAAP %.4f (%+.1f %% vs 0.197)" % (pn * k, pF * k, 100 * (pF * k / 0.197 - 1)))
    p = np.gradient(phi, t)
    L.append("FLAAP roll rate at t = 3 s (aileron held 2 s longer, short run only 3 s): %.4f rad/s (pb/2Va %.4f)" % (p[-1], p[-1] * k))
    (OUT / "ha146b_compare.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
