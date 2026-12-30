"""Case 17: FLAAP g and f of the 5 modes at V = M a (sea level, density 1.2245 kg/m3, structural damping 0) vs ZAERO crop.out.

Run from the repository root after running the config_crop_*.txt files:
  python -X utf8 validation/17_flutter_supersonic_complex_crop/input/compare_crop.py
Writes output/comparison.txt.  FLAAP branch m = ZAERO mode m (modes 1-5 of crop.f06).
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO)
from flaap.io.results_txt import parse_txt  # noqa: E402

A = 340.27872


def ref():
    t = parse_txt(open(os.path.join(HERE, "reference_crop_zaero_vgf.txt"), encoding="utf-8").read())["tables"]["vgf"]
    return {(r[0], int(r[1])): (r[2], r[3]) for r in t["rows"]}


def flaap(tag):
    p = os.path.join(HERE, "..", "output", tag, "flutter_pk.txt")
    if not os.path.exists(p):
        return None
    t = parse_txt(open(p, encoding="utf-8").read())["tables"]
    out = {}
    for k, v in t.items():
        m = re.fullmatch(r"branch\.(\d+)", k)
        if m:
            c = v["columns"]
            out[int(m.group(1))] = (np.array([r[c.index("V")] for r in v["rows"]], float),
                                    np.array([r[c.index("g")] for r in v["rows"]], float),
                                    np.array([r[c.index("freq_hz")] for r in v["rows"]], float))
    return out


def main():
    R = ref()
    L = ["% FLAAP vs ZAERO crop.out at V = M a: g and f of modes 1-5 (ZAERO grid: wing 5 x 5, body 10 x 4 / cylinder 5 x 4)",
         "% dg = g_FLAAP - g_ZAERO, df_pct = 100 (f_FLAAP / f_ZAERO - 1); sign = same sign of g", "table comparison",
         "mach method mode g_zaero g_flaap dg f_zaero f_flaap df_pct sign"]
    for m in (0.7, 0.8, 0.9, 0.95, 1.05, 1.1, 1.2):
        tag = "crop_M" + f"{m:g}".replace(".", "p")
        br = flaap(tag)
        if br is None:
            continue
        for md in range(1, 6):
            V, g, f = br[md]
            v = m * A
            gi, fi = np.interp(v, V, g), np.interp(v, V, f)
            gz, fz = R[(m, md)]
            L.append(f"{m:g} {'zona6' if m < 1 else 'zona7+cyl'} {md} {gz:.4f} {gi:.4f} {gi - gz:+.4f} {fz:.3f} {fi:.3f} "
                     f"{100 * (fi / fz - 1):+.2f} {int(np.sign(gi) == np.sign(gz))}")
    L.append("end")
    open(os.path.join(HERE, "..", "output", "comparison.txt"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
