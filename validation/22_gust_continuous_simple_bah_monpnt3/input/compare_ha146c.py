"""MSC Nastran HA146C (random gust, BAH wing): FLAAP reaction forces at GRID 11 against the printed SPC forces.

Run from the repository root:  python -X utf8 validation/22_gust_continuous_simple_bah_monpnt3/input/compare_ha146c.py [--variants]
Writes output/ha146c_compare.txt.  FLAAP reaction_dofs 11 rx / ry / rz = Nastran R1 / R2 / R3 (N m per m/s of gust; x 0.224809 = in-lb per in/s).
RMS and N0 follow the Nastran convention: trapezoid rule over the 81 frequency lines of the deck (0.001, 0.125 .. 10 Hz) of
|H|^2 S(f) with S = TABRND1 1032 interpolated linearly."""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from flaap import gust as G                                   # noqa: E402
from flaap.launcher import run_config                         # noqa: E402

CFG = HERE / "config_ha146c_random_gust.txt"
OUT = HERE.parent / "output"
NM_PER_MS_TO_INLB_PER_INS = 0.2248089431          # (N m / (m/s)) -> (in-lb / (in/s))
NM_TO_INLB = 8.850745791
INCH = 0.0254


def read_ref():
    rows, scal, on = [], {}, False
    for ln in (HERE / "reference_msc_nastran_ha146c.txt").read_text().splitlines():
        if ln.startswith("table"):
            on = True
        elif ln.startswith("end"):
            on = False
        elif on:
            rows.append([float(x) for x in ln.split()])
        elif not ln.startswith("%") and len(ln.split()) >= 2:
            k, v = ln.split()[:2]
            try:
                scal[k] = float(v)
            except ValueError:
                pass
    return np.array(rows), scal


def table_from_deck():
    toks = None
    f, S = [], []
    txt = (HERE / "ha146c.bdf").read_text().splitlines()
    i = [k for k, l in enumerate(txt) if l.startswith("TABRND1")][0]
    import re
    for l in txt[i + 1:]:
        body = l[8:] if l.startswith("+") else l
        for a in range(0, len(body[:72]), 16):
            x, y = body[a:a + 8].strip(), body[a + 8:a + 16].strip()
            if x and x != "ENDT" and y and y != "ENDT":
                def fl(s):
                    return float(re.sub(r"([0-9.])([+-][0-9]+)$", r"\1e\2", s))
                f.append(fl(x)); S.append(fl(y))
        if "ENDT" in l:
            break
    return np.array(f), np.array(S)


def run(overrides, tag):
    cap = {}
    orig = G.turbulence_stats

    def spy(omega, Hw, V, labels, *a, **k):
        cap.update(omega=np.array(omega), H=np.array(Hw), labels=list(labels))
        return orig(omega, Hw, V, labels, *a, **k)
    G.turbulence_stats = spy
    try:
        run_config(CFG, output_dir=str(OUT / f"ha146c{tag}"), verbose=False, overrides=overrides)
    finally:
        G.turbulence_stats = orig
    return cap["omega"] / (2 * np.pi), cap["H"], cap["labels"]


def stats(f, H, S):
    m = lambda y, p=0: np.trapz(y * f ** p, f)                # noqa: E731
    P = np.abs(H) ** 2 * S * INCH ** 2
    return np.sqrt(m(P)) * NM_TO_INLB, np.sqrt(m(P, 2) / m(P))


def main():
    ref, scal = read_ref()
    ft, St = table_from_deck()
    out = ["% FLAAP vs MSC Nastran HA146C (random gust, BAH wing): SPC force at GRID 11 (Listing 9-9), per unit gust amplitude 1 in/s; deck lines 0.001, 0.125 .. 10 Hz"]
    cases = [("", {}, "base: direct GAFs, cubic in k, k = 0 .001 .02 .10 .50, g .03")]
    if "--variants" in sys.argv:
        cases += [("_lin", {"gaf_interp": "linear"}, "linear interpolation in k"),
                  ("_nok0", {"k_list": [0.001, 0.02, 0.10, 0.50]}, "k = 0 left out (MKAERO1 only)"),
                  ("_g0", {"structural_damping_g": 0.0}, "g = 0"),
                  ("_dense", {"k_list": [0.0, 0.001, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.125, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5]},
                   "dense k (18 values 0 .. 0.5, cubic): DLM almost without interpolation error")]
    for tag, ov, desc in cases:
        f, H, labels = run(ov, tag)
        assert np.allclose(f, ref[:, 0], atol=1e-5), "frequency lines differ from the deck"
        S = np.interp(f, ft, St)
        out.append("")
        out.append(f"[{desc}]")
        out.append("  gust input RMS on the lines %.6f (Nastran %.6f)" % (np.sqrt(np.trapz(S, f)), scal["gust_rms_input"]))
        for lab, col, nm in (("reaction11.mx", 1, "R1"), ("reaction11.my", 3, "R2"), ("reaction11.mz", 5, "R3")):
            h = H[:, labels.index(lab)] * NM_PER_MS_TO_INLB_PER_INS
            mag, ph = np.abs(h), np.degrees(np.angle(h)) % 360
            out.append(f"  {nm}: f [Hz], |H| FLAAP, |H| Nastran, difference, phase FLAAP, phase Nastran, difference [deg]")
            for i in (0, 1, 2, 4, 8, 16, 24, 32, 40, 48, 56, 64, 72, 80):
                dp = (ph[i] - ref[i, col + 1] + 180) % 360 - 180
                out.append(f"    {f[i]:8.4f} {mag[i]:12.2f} {ref[i, col]:12.2f} {100 * (mag[i] / ref[i, col] - 1):+8.2f} %  {ph[i]:8.2f} {ref[i, col + 1]:8.2f} {dp:+7.2f}")
            sel = f <= 2.0
            out.append("    mean |difference| of the magnitude, f <= 2 Hz: %.2f %%; f > 2 Hz: %.2f %% (max %.1f %%)" % (
                100 * np.mean(np.abs(mag[sel] / ref[sel, col] - 1)), 100 * np.mean(np.abs(mag[~sel] / ref[~sel, col] - 1)),
                100 * np.max(np.abs(mag[~sel] / ref[~sel, col] - 1))))
        h = H[:, labels.index("reaction11.mz")]
        rms, n0 = stats(f, h, S)
        out.append("  R3 RMS %.1f in-lb (Nastran %.1f: %+.2f %%), N0 %.4f Hz (Nastran %.6f: %+.2f %%)" % (
            rms, scal["R3_rms"], 100 * (rms / scal["R3_rms"] - 1), n0, scal["R3_N0_hz"], 100 * (n0 / scal["R3_N0_hz"] - 1)))
        out.append("  A = RMS / input gust RMS: %.1f lb-sec (guide 20,502; textbook strip theory 16,035: %+.1f %%)" % (
            rms / np.sqrt(np.trapz(S, f)), 100 * (rms / np.sqrt(np.trapz(S, f)) / 16035.0 - 1)))
    (OUT / "ha146c_compare.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    main()
