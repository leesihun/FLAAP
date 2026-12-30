"""Compare a TSD pitch response with the BSCW Tab 863 taps (input/reference_bscw_tab863.txt).
usage: python compare_bscw.py RUN [--per-degree-already]
RUN = a launcher run folder with tsd_periodic.npz (config_bscw_*.txt) or an .npz written by run_fine156.py.
Metrics (all per degree of pitch amplitude, 60 % span, M 0.70, 10 Hz):
  11-point   complex relative RMS ||calc-ref|| / ||ref|| and phase RMS of dCp = Cp_lower - Cp_upper at the 11 lower-surface taps in
             0.10 <= x/c <= 0.91 (reference upper Cp interpolated to those x/c)
  resultants normal force and nose-up moment about 0.30 c, integrated over the measured taps (0.103 ... 0.901) on the union of knots
"""
import sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.aero.harmonic_taps import compare_section


def read_reference():
    tab = (here / "input/reference_bscw_tab863.txt").read_text().split("table taps")[1].split("end")[0].split("\n")[2:]
    side = {"upper": ([], []), "lower": ([], [])}
    for ln in tab:
        p = ln.split()
        if len(p) == 6:
            side[p[0]][0].append(float(p[1])); side[p[0]][1].append(complex(float(p[2]), float(p[3])))
    return {k: (np.array(x), np.array(v)) for k, (x, v) in side.items()}


def load(path):
    path = Path(path)
    f = path / "tsd_periodic.npz" if path.is_dir() else path
    with np.load(f, allow_pickle=False) as d:
        if "cp_upper" in d and "harmonic" in d:                 # launcher periodic response, peak complex amplitude
            amp = float(d["amplitude_deg"])
            return d["xi"][0], d["eta"], d["cp_upper"][1] / amp, d["cp_lower"][1] / amp
        return d["x"], d["eta"], d["upper"], d["lower"]          # run_fine156.py: already per degree


def stats(pred, ref):
    rel = np.linalg.norm(pred - ref) / np.linalg.norm(ref)
    ph = np.angle(pred * ref.conj(), deg=True)
    return 100 * rel, float(np.sqrt(np.mean(ph ** 2)))


def main(path):
    ref = read_reference()
    (xu, pu), (xl, pl) = ref["upper"], ref["lower"]
    x, eta, up, lo = load(path)
    j = min(max(np.searchsorted(eta, 0.6), 1), len(eta) - 1)
    fr = (0.6 - eta[j - 1]) / (eta[j] - eta[j - 1])
    xp = xl[(xl >= .1) & (xl <= .91)]
    r11 = np.interp(xp, xl, pl) - np.interp(xp, xu, pu)
    jump = (1 - fr) * (lo - up)[j - 1] + fr * (lo - up)[j]
    c11 = np.interp(xp, x, jump)
    rel, ph = stats(c11, r11)
    print(f"11-point dCp: relative RMS {rel:.2f} %, phase RMS {ph:.2f} deg  (n = {len(xp)})")
    res = compare_section(x, eta, up, lo, station=.6, xu=xu, pu=pu, xl=xl, pl=pl, axis=.30, interval=(.103, .901))
    for name, key in (("normal force", 0), ("nose-up moment", 1)):
        a, b = res["reference"][key], res["sampled"][key]
        print(f"{name:15s} ref {a.real:+.5f}{a.imag:+.5f}i   FLAAP {b.real:+.5f}{b.imag:+.5f}i   "
              f"complex diff {100 * abs(b - a) / abs(a):.1f} %   imag part sign {'same' if a.imag * b.imag > 0 else 'OPPOSITE'}")
    for s in ("upper", "lower"):
        m = res[s]["metrics"]
        print(f"{s} taps: n {m['count']}, relative L2 {100 * m['relative_l2']:.1f} %, phase RMS {m['phase_rms_deg']:.1f} deg")
    return rel, ph, res


if __name__ == "__main__":
    main(sys.argv[1])
