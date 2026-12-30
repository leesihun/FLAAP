"""Digitising of NASA TN D-7677 figures for validation case 82 (Bell 25-ft proprotor on a cantilever wing).

    python -X utf8 validation/82_whirl_tiltrotor_wing_tnd7677/input/digitize_tnd7677.py PDF [--check]

PDF = the report (tnd7677.pdf, SHA-256 d4195b91d2dd4531c4ca209e98dc85894171d2a66309fde1938e8edd80df9a6c; kept outside the
case, validation/research/run_2026-12-16/dl/tnd7677/).  The PDF is only rendered (PyMuPDF, page images); nothing in it
is executed.  Writes digitized_tnd7677.txt next to this script.

Method (same for every figure)
------------------------------
1. Render the page at zoom 3 (216 dpi); Figure 30 is printed landscape and is turned by -90 deg.
2. Remove the scan skew by turning the image by the angle of the figure's x-axis line (measured as the darkest row
   in 30-px column strips at both ends of the axis; angles in SKEW below).
3. Calibrate each panel linearly from its tick marks: the pixel position of a tick is the mean column (row) of the
   dark pixels of the short tick line next to the axis; the tick values are the printed labels.  The pixel
   positions are recorded below (CAL) and re-measured by --check.
4. Test points (open / filled circles): centres from a ring template (dark annulus, light inside) and, for the
   filled symbols of Fig. 33, a disk template; every detection was checked on an overlay; overlapping symbols the
   template misses were added by eye (marked 'manual').  The centres are recorded below (CIRCLES).
5. Theory curves (Johnson's 'present theory', solid line): followed column by column from a start point, taking
   the dark run nearest to the extrapolated position (TRACE); where the solid line meets a dashed Bell-theory line at
   a small angle the follower can change lines, so those parts are cut and replaced by points read by eye from the
   dark runs of single columns (recorded as MANUAL).  Each trace was checked on an overlay.

Uncertainty: tick positions +-1 px, symbol centres +-1.5 px, line centres +-1.5 px (lines are 4-6 px wide).  In
values (one pixel ~ 0.00028 in damping ratio, 0.0055 /rev, 0.27 kn on Fig. 28): damping ratio +-0.001 for the test
symbols and +-0.0007 for the curves, frequency +-0.01 /rev, speed +-0.5 kn.  The drafting of the original figures
(line width ~0.6 mm on the printed page) is of the same size.  The scatter of the test data themselves (repeat
points differ by up to 0.004 in Fig. 28(b) and up to 0.04 in Fig. 28(d)) is much larger than the digitising error.
"""
from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "digitized_tnd7677.txt"
SHA256 = "d4195b91d2dd4531c4ca209e98dc85894171d2a66309fde1938e8edd80df9a6c"
KN = 0.514444                      # m/s per knot

# PDF page (printed page = PDF page - 14), skew angle [deg] applied with PIL rotate, extra rotation
SKEW = {14: (192, -0.85, 0), 16: (194, -0.8523, 0), 28: (219, 0.7414, 0), 29: (220, 0.0, 0), 30: (221, 0.0, -90),
        31: (222, -0.47, 0), 33: (224, -0.8718, 0)}

# panel calibrations: (pixel, value) pairs of ticks along x and y (a least-squares line through them)
CAL = {
    "14a": {"x": [(519.0, .1), (637.0, .2), (760.0, .3), (881.5, .4), (998.5, .5), (1119.0, .6), (1240.0, .7),
                  (1364.0, .8), (1484.0, .9), (1605.0, 1.0)],
            "y": [(335.0, 30), (457.5, 20), (580.0, 10), (703.0, 0), (823.0, -10)]},
    "16b": {"x": [(481.5, .2), (603.0, .4), (724.0, .6), (843.5, .8), (964.5, 1.0), (1087.0, 1.2), (1212.5, 1.4),
                  (1331.5, 1.6), (1451.5, 1.8), (1574.5, 2.0)],
            "y": [(1100.0, 3.0), (1400.5, 2.0), (1705.0, 1.0)]},
    "28": {"x": [(478.0, 0), (665.5, 50), (852.5, 100), (1041.5, 150), (1229.2, 200), (1412.5, 250)]},
    "28a": {"y": [(255.5, 2.0), (443.5, 1.0), (629.5, 0.0)]},
    "28b": {"y": [(679.5, .05), (873.0, 0.0)]},
    "28c": {"y": [(925.0, .05), (1113.5, 0.0)]},
    "28d": {"y": [(1164.5, .10), (1353.0, .05), (1540.5, 0.0)]},
    "29a": {"x": [(953.0, 500), (1227.0, 600)], "y": [(411.0, .05), (682.0, 0.0)]},
    "29b": {"x": [(956.5, 500), (1232.0, 600)], "y": [(836.0, .05), (1107.0, 0.0)]},
    "29c": {"x": [(962.5, 500), (1234.5, 600)], "y": [(1234.5, .05), (1505.0, 0.0)]},
    "30a": {"x": [(668.0, 50), (848.0, 100), (1024.5, 150), (1205.0, 200)], "y": [(220.0, 2), (399.0, 1), (580.0, 0)]},
    "30b": {"x": [(1511.5, 50), (1689.0, 100), (1869.5, 150), (2049.0, 200)],
            "y": [(224.5, .10), (404.0, .05), (584.0, 0.0)]},
    "30d": {"x": [(1510.5, 50), (1688.5, 100), (1868.5, 150), (2048.5, 200)],
            "y": [(631.0, .10), (812.0, .05), (990.0, 0.0)]},
    "31": {"x": [(770.0, 300), (949.5, 400), (1128.0, 500), (1305.5, 600)]},
    "31q150": {"y": [(313.5, .05), (490.0, 0.0)]}, "31p150": {"y": [(634.5, .05), (811.0, 0.0)]},
    "31q170": {"y": [(994.5, .05), (1173.0, 0.0)]}, "31p170": {"y": [(1310.0, .05), (1489.0, 0.0)]},
    "33a": {"x": [(486.0, 0.0), (972.0, .5), (1458.0, 1.0)],
            "y": [(526.5, .05), (624.0, .04), (722.5, .03), (819.0, .02), (914.0, .01), (1012.0, 0.0)]},
    "33b": {"x": [(486.0, 0.0), (967.0, .5), (1456.0, 1.0)], "y": [(1173.0, 2.0), (1419.0, 1.0), (1658.0, 0.0)]},
}

# test symbols (pixel centres on the de-skewed page image).  Fig. 28: 'V knots'; Fig. 29 / 31: rotor rpm.
CIRCLES = {
    "28a_p": [(780, 375), (856, 386), (930, 401), (968, 390), (1005, 394), (1043, 393), (1137, 398), (1229, 393)],
    "28a_q2": [(781, 502), (855, 499), (930, 497), (968, 489), (1006, 497)],
    "28a_q1": [(780, 553), (856, 553), (932, 555), (967, 558), (1006, 555), (1043, 560), (1137, 559), (1230, 559)],
    "28b": [(779, 806), (853, 815), (928, 770), (966, 765), (1004, 728), (1041, 740), (1044.5, 748.5),   # manual
            (1087, 712), (1137, 717), (1231, 709)],
    "28c": [(852, 946), (928, 993)],
    "28d": [(779, 1448), (855, 1300), (929, 1422), (967, 1388), (1005, 1309), (1040, 1436), (1136, 1429),
            (1229, 1283)],
    "29a": [(750, 442), (899, 527), (1136, 491)],
    "29b": [(753, 822), (839, 874), (1139, 965)],
    "29c": [(845, 1316), (845, 1326), (1146, 1387)],                           # 845,1326 manual (overlap)
    "30a_p": [(848, 318), (884, 318), (920, 318), (974, 308), (992, 330), (1044, 320), (1064, 346), (1100, 354)],
    "30a_q2": [(1045, 467)],
    "30a_q1": [(740, 513), (813, 513), (848, 512), (884, 514), (919, 514), (972, 515), (990, 514), (1008, 518),
               (1043, 515), (1062, 518), (1099, 521), (1133, 527), (1169, 532)],
    "30b": [(1583, 506), (1654, 481), (1690, 471), (1726, 447), (1762, 440), (1805, 420), (1816, 420), (1835, 436),
            (1852, 448), (1870, 424), (1888, 402), (1906, 397), (1942, 418), (1977, 395), (2014, 422), (2068, 360)],
    "30d": [(1688, 861), (1725, 852), (1763, 866), (1815, 791), (1833, 834), (1868, 848), (1887, 848), (1905, 810),
            (1940, 763)],
    "31q150": [(644, 330), (696, 298), (773, 360), (821, 314), (876, 359), (927, 366), (977, 363), (1040, 369),
               (1122, 384), (1175, 391), (1228, 385), (1288, 386)],
    "31p150": [(641, 668), (975, 693), (1038, 675), (1120, 671), (1173, 685), (1227, 664), (1286, 704)],
    "31q170": [(693, 975), (701, 1004), (834, 975), (933, 1014), (983, 1057)],
    "31p170": [(693, 1260), (705, 1260), (986, 1344)],                         # 693 / 705 manual (overlap)
    "33a_full": [(705, 838), (760, 857), (816, 743), (844, 733), (860, 635), (897, 674), (898, 686),  # 898 manual
                 (932, 597), (965, 607), (1032, 587)],
    "33a_quarter": [(869, 801), (978, 733), (1032, 704), (1090, 647), (1142, 627), (1206, 566), (1227, 566),
                    (1251, 605), (1274, 645), (1305, 579), (1335, 519)],
}
# rotor inflow ratio V / Omega R printed under the Fig. 30 test points above 155 kn (rotor speed raised at the
# collective limit), by panel and symbol index
FIG30_MU = {"30b": {11: .840, 12: .840, 13: .832, 14: .832, 15: .853}, "30d": {7: .840, 8: .840},
            "30a_q1": {9: .840, 10: .840, 11: .832, 12: .832}, "30a_p": {6: .840, 7: .840}}

# solid-line followers: (start x, start y, end x, keep x-range)
TRACE = {
    "14a": (420, 237.0, 1600, (420, 1600)),
    "16b_229": (535, 1104.5, 1400, (535, 1362)), "16b_350": (535, 1420.0, 1260, (535, 1218)),
    "16b_458": (535, 1516.0, 1420, (535, 1360)), "16b_550": (535, 1569.5, 1260, (535, 1218)),
    "28a_p": (580, 376.0, 760, (580, 750)), "28a_q2": (580, 504.5, 760, (580, 750)),
    "28a_q1": (580, 553.5, 760, (580, 750)),
    "28b": (580, 828.5, 1345, (580, 1282)), "28c": (580, 931.0, 1345, (580, 1345)),
    "28d": (580, 1460.5, 1345, (580, 1345)),
    "29a": (720, 384.5, 1240, (720, 1140)), "29b": (720, 856.5, 1240, (720, 1240)),
    "29c": (720, 1288.0, 1240, (720, 1240)),
    "30b": (1460, 528.0, 2090, (1460, 1868)), "30d": (1460, 916.5, 2090, (1460, 2090)),
    "31q150": (640, 282.5, 1310, (640, 1310)), "31p150": (660, 595.0, 1310, (660, 1310)),
    "31q170": (1300, 1115.0, 640, (725, 1300)), "31p170": (1300, 1394.0, 630, (630, 1300)),
    # Fig. 33: the full-stiffness solid line is steep near its peak (wider dark runs); the short-dash 'no lag' line
    # is followed from its right end leftwards with a narrow window (left of 720 px it merges with the solid line)
    "33a_full": (560, 903.0, 1050, (560, 1042), {"maxlen": 25, "win": 6}),
    "33a_nolag": (1120, 615.0, 600, (720, 1120), {"maxlen": 12, "win": 4}),
    "33b_lag": (580, 1471.0, 1440, (580, 1428), {"maxlen": 12, "win": 6}),
}
# points read by eye from the dark runs of single columns where a follower is not reliable
MANUAL = {
    "28b": [(1300, 720.5), (1310, 723.0), (1320, 725.0)],                      # solid after it crosses the long-dash line
    "29a": [(1150, 530.5), (1180, 539.5), (1200, 545.5), (1215, 550.5)],   # solid above the merging long dash
    "30b": [(1885, 368.5), (1930, 367.0), (1980, 375.5), (2030, 377.0), (2066, 382.0)],   # actual-rpm branch
    "31q170": [(648, 932.0)],
}


def _fit(pairs):
    p = np.asarray(pairs, float)
    return np.polyfit(p[:, 0], p[:, 1], 1)


def page_image(pdf, fig):
    import fitz
    from PIL import Image
    page, skew, turn = SKEW[fig]
    doc = fitz.open(pdf)
    pix = doc[page - 1].get_pixmap(matrix=fitz.Matrix(3.0, 3.0))
    im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples).convert("L")
    if turn:
        im = im.rotate(turn, expand=True)
    if skew:
        im = im.rotate(skew, resample=Image.BICUBIC, fillcolor=255)
    return im


def _runs(col, y0):
    idx = np.nonzero(col)[0]
    out = []
    for i in idx:
        if out and i - out[-1][-1] <= 1:
            out[-1].append(i)
        else:
            out.append([i])
    return [(y0 + float(np.mean(c)), len(c)) for c in out]


def follow(im, x0, y0, x1, win=5, maxlen=9, gap_max=40):
    """Dark line through (x0, y0) followed column by column to x1 (nearest dark run to the extrapolated row)."""
    a = np.asarray(im).astype(float) < 150
    d = 1 if x1 > x0 else -1
    pts, y, slope, miss = [(x0, y0)], y0, 0.0, 0
    for x in range(x0 + d, x1, d):
        pred = y + slope
        lo, hi = int(pred - win - miss), int(pred + win + miss) + 1
        cs = [c for c in _runs(a[lo:hi, x], lo) if c[1] <= maxlen]
        if not cs:
            miss += 1
            y = pred
            if miss > gap_max:
                break
            continue
        yy = min(cs, key=lambda c: abs(c[0] - pred))[0]
        if len(pts) >= 6:
            xp, yp = pts[-6]
            slope = (yy - yp) / abs(x - xp)
        y, miss = yy, 0
        pts.append((x, yy))
    return sorted(pts)


def conv(key, pts, xkey=None):
    cx = _fit(CAL[xkey or key]["x"])
    cy = _fit(CAL[key]["y"])
    return [(float(np.polyval(cx, x)), float(np.polyval(cy, y))) for x, y in pts]


def _thin(pts, dx):
    """Points of a trace every dx (x units), each the median of the trace within +-dx/2."""
    p = np.asarray(pts, float)
    out = []
    for x in np.arange(math.ceil(p[0, 0] / dx) * dx, p[-1, 0] + 1e-9, dx):
        m = np.abs(p[:, 0] - x) <= dx / 2
        if m.sum() >= 3:
            out.append((float(x), float(np.median(p[m, 1]))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf")
    ap.add_argument("--check", action="store_true", help="re-detect the symbols and print the differences")
    a = ap.parse_args()
    h = hashlib.sha256(Path(a.pdf).read_bytes()).hexdigest()
    if h != SHA256:
        raise SystemExit(f"PDF SHA-256 {h} is not the one this digitising was made on ({SHA256})")
    figs = {k: page_image(a.pdf, k) for k in SKEW}
    L = ["% Digitised from NASA TN D-7677 (W. Johnson, 1974) by digitize_tnd7677.py (method and uncertainty: its",
         "% docstring).  Values are read off the figures; uncertainty: damping ratio +-0.001 (test symbols) / +-0.0007",
         "% (curves), frequency +-0.01 /rev, speed +-0.5 kn, r/R +-0.003, twist +-0.3 deg, nu_zeta +-0.015 /rev.",
         f"source_sha256  {SHA256}",
         "% printed page = PDF page - 14.  'theory' = Johnson's 'present theory' (solid line); test = 'Experiment'.", ""]

    def table(name, cols, rows, note):
        L.append(f"% {note}")
        L.append(f"table {name}")
        L.append("  " + " ".join(cols))
        for r in rows:
            L.append("  " + " ".join(f"{v:.5g}" if isinstance(v, float) else str(v) for v in r))
        L.append("end")
        L.append("")

    tr = {}
    for k, (x0, y0, x1, keep, *opt) in TRACE.items():
        fig = int(k[:2])
        p = follow(figs[fig], x0, y0, x1, **(opt[0] if opt else {}))
        tr[k] = [(x, y) for x, y in p if keep[0] <= x <= keep[1]]
    for k, pts in MANUAL.items():
        if k in tr:
            tr[k] = sorted(tr[k] + pts)

    # Fig. 14(a) twist (Bell = solid)
    tw = _thin(conv("14a", tr["14a"]), 0.05)
    table("fig14a_twist", ["r_over_R", "theta_minus_theta75_deg"], tw,
          "Fig. 14(a), printed p.178 (PDF 192): Bell blade twist theta - theta_0.75 [deg] (solid line)")
    # Fig. 16(b) lag frequency
    rows = []
    curves = {r: dict(_thin(conv("16b", tr[f"16b_{r}"]), 0.05)) for r in (229, 350, 458, 550)}
    for mu in sorted(set().union(*curves.values())):
        rows.append([mu] + [curves[r].get(mu, float("nan")) for r in (229, 350, 458, 550)])
    table("fig16b_lag_frequency", ["V_over_OmegaR", "nu_229rpm", "nu_350rpm", "nu_458rpm", "nu_550rpm"], rows,
          "Fig. 16(b), printed p.180 (PDF 194): rotating lag frequency nu_zeta [per rev] vs V / Omega R (nan: no curve)")
    # Fig. 28
    for pnl, q in (("28a_q1", "q1"), ("28a_q2", "q2"), ("28a_p", "p")):
        table(f"fig28a_test_{q}", ["V_kn", "freq_per_rev"], conv("28a", CIRCLES[pnl], "28"),
              f"Fig. 28(a), printed p.205 (PDF 219): test frequency of mode {q} [per rev], 458 rpm, full-stiffness wing")
        table(f"fig28a_theory_{q}", ["V_kn", "freq_per_rev"], _thin(conv("28a", tr[pnl], "28"), 5.0),
              f"Fig. 28(a): Johnson theory frequency of {q} (solid line, read only below 73 kn where it is not "
              "covered by the Bell-theory lines)")
    for pnl, q in (("28b", "q1"), ("28c", "q2"), ("28d", "p")):
        table(f"fig28_test_{q}", ["V_kn", "zeta"], conv(pnl, CIRCLES[pnl], "28"),
              f"Fig. 28({pnl[-1]}), printed p.205 (PDF 219): test damping ratio of {q}, 458 rpm, full-stiffness wing")
        table(f"fig28_theory_{q}", ["V_kn", "zeta"], _thin(conv(pnl, tr[pnl], "28"), 5.0),
              f"Fig. 28({pnl[-1]}): Johnson theory damping ratio of {q} (solid line)")
    # Fig. 29
    for pnl, V in (("29a", 185), ("29b", 162), ("29c", 150)):
        table(f"fig{pnl}_test_q1", ["rpm", "zeta"], conv(pnl, CIRCLES[pnl]),
              f"Fig. 29({pnl[-1]}), printed p.206 (PDF 220): test q1 damping, rpm sweep at {V} kn, full-stiffness wing")
        table(f"fig{pnl}_theory_q1", ["rpm", "zeta"], _thin(conv(pnl, tr[pnl]), 5.0),
              f"Fig. 29({pnl[-1]}): Johnson theory q1 damping at {V} kn (solid line)")
    # Fig. 30
    for pnl, q, cal in (("30a_q1", "q1", "30a"), ("30a_q2", "q2", "30a"), ("30a_p", "p", "30a")):
        mu = FIG30_MU.get(pnl, {})
        rows = [[v, f, mu.get(i, float("nan"))] for i, (v, f) in enumerate(conv(cal, CIRCLES[pnl]))]
        table(f"fig30a_test_{q}", ["V_kn", "freq_per_rev", "V_over_OmegaR_printed"], rows,
              f"Fig. 30(a), printed p.207 (PDF 221): test frequency of {q}, quarter-stiffness wing, 229 rpm up to 155 kn "
              "(above: rotor speed raised, V / Omega R printed under the points)")
    for pnl, q in (("30b", "q1"), ("30d", "p")):
        mu = FIG30_MU.get(pnl, {})
        rows = [[v, z, mu.get(i, float("nan"))] for i, (v, z) in enumerate(conv(pnl, CIRCLES[pnl]))]
        table(f"fig30_test_{q}", ["V_kn", "zeta", "V_over_OmegaR_printed"], rows,
              f"Fig. 30({pnl[-1]}), printed p.207 (PDF 221): test damping of {q}, quarter-stiffness wing, 229 rpm "
              "(above 155 kn the rotor speed rises: V / Omega R as printed)")
        table(f"fig30_theory_{q}", ["V_kn", "zeta"], _thin(conv(pnl, tr[pnl]), 5.0),
              f"Fig. 30({pnl[-1]}): Johnson theory damping of {q} with the actual rotor speed (solid line)")
    # Fig. 31
    for pnl, q, V in (("31q150", "q1", 150), ("31p150", "p", 150), ("31q170", "q1", 170), ("31p170", "p", 170)):
        table(f"fig31_test_{q}_{V}kn", ["rpm", "zeta"], conv(pnl, CIRCLES[pnl], "31"),
              f"Fig. 31, printed p.208 (PDF 222): test {q} damping, rpm sweep at {V} kn, quarter-stiffness wing")
        table(f"fig31_theory_{q}_{V}kn", ["rpm", "zeta"], _thin(conv(pnl, tr[pnl], "31"), 5.0),
              f"Fig. 31: Johnson theory {q} damping at {V} kn (solid line)")
    # Fig. 33
    for k, what in (("33a_full", "full-stiffness wing (open symbols, = Fig. 28(b) points)"),
                    ("33a_quarter", "quarter-stiffness wing (filled symbols)")):
        table(f"fig{k}_test_q1", ["V_over_OmegaR", "zeta"], conv("33a", CIRCLES[k]),
              f"Fig. 33(a), printed p.210 (PDF 224): test q1 damping vs V / Omega R, {what}")
    table("fig33a_theory_q1_full", ["V_over_OmegaR", "zeta"], _thin(conv("33a", tr["33a_full"]), 0.02),
          "Fig. 33(a): Johnson theory q1 damping, full-stiffness wing (solid line)")
    table("fig33a_theory_q1_nolag", ["V_over_OmegaR", "zeta"], _thin(conv("33a", tr["33a_nolag"]), 0.02),
          "Fig. 33(a): Johnson theory q1 damping, full-stiffness wing without the zeta_1C, zeta_1S lag DOFs (short "
          "dash; the quarter-stiffness long-dash line lies within 0.001)")
    table("fig33b_theory_lag_regressive", ["V_over_OmegaR", "freq_per_rev"], _thin(conv("33b", tr["33b_lag"]), 0.05),
          "Fig. 33(b): Johnson theory frequency of the zeta - 1 (regressive lag) mode, full-stiffness wing")
    OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"wrote {OUT}")

    if a.check:
        from scipy.signal import fftconvolve
        for k, pts in CIRCLES.items():
            fig = int(k[:2])
            im = (np.asarray(figs[fig]).astype(float) < 150).astype(float)
            R = 11
            yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
            rr = np.hypot(xx, yy)
            ring = ((rr >= 4.5) & (rr <= 9.0)).astype(float)
            s = fftconvolve(im, ring[::-1, ::-1], mode="same") / ring.sum()
            for x, y in pts:
                x, y = int(round(x)), int(round(y))
                w = s[y - 3:y + 4, x - 3:x + 4]
                j = np.unravel_index(np.argmax(w), w.shape)
                print(f"{k:12s} {x:5d} {y:5d}  peak offset {j[1] - 3:+d} {j[0] - 3:+d}")


if __name__ == "__main__":
    main()
