"""Pressure-distribution figure for case 83: FLAAP with and without the turbulent boundary layer against the Tab 863 taps.

Reads output/lin_viscous_nx24.npz and output/lin_inviscid_nx24.npz (run_viscous.py) and input/reference_bscw_tab863.txt
through compare_bscw.py / compare_regions.py (dCp = lower - upper at the 11 lower taps 0.10 <= x/c <= 0.91, 60 % span,
per degree of pitch).  Writes output/fig_bscw_dcp_tab863.png.
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

CASE = Path(__file__).resolve().parent
sys.path.insert(0, str(CASE))
import compare_bscw as cb  # noqa: E402
import compare_regions as cr  # noqa: E402

for f in ("Malgun Gothic", "NanumGothic", "AppleGothic"):
    if any(f == x.name for x in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = f
        break
plt.rcParams["axes.unicode_minus"] = False

GREEN, GREY, ORANGE, INK, BLUE = "#0F5C4D", "#8A94A0", "#D9480F", "#1F2933", "#3B6EA8"

ref = cb.read_reference()
(xu, pu), (xl, pl) = ref["upper"], ref["lower"]
xp = xl[(xl >= .1) & (xl <= .91)]
rdc = np.interp(xp, xl, pl) - np.interp(xp, xu, pu)


def curve(path):
    x, eta, up, lo = cb.load(path)
    j = min(max(np.searchsorted(eta, 0.6), 1), len(eta) - 1)
    fr = (0.6 - eta[j - 1]) / (eta[j] - eta[j - 1])
    jump = (1 - fr) * (lo - up)[j - 1] + fr * (lo - up)[j]
    xs = x[(x >= 0.05) & (x <= 0.95)]
    return xs, np.interp(xs, x, jump)


vis = CASE / "output" / "lin_viscous_nx24.npz"
inv = CASE / "output" / "lin_inviscid_nx24.npz"
xs, fv = curve(vis)
_, fi = curve(inv)
rv = cr.rms(cr.dcp_at_taps(vis)[1], rdc)
ri = cr.rms(cr.dcp_at_taps(inv)[1], rdc)

fig, ax = plt.subplots(1, 2, figsize=(13.0, 5.2), dpi=200)
for a in ax:
    a.axvspan(0.5, 0.91, color="#FDE9DF", zorder=0)
    a.grid(color="#E5E7EB", lw=0.8)
    a.set_xlabel("x/c (시위 방향 위치)", fontsize=13)
    a.tick_params(labelsize=12)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
ax[0].plot(xs, np.abs(fv), color=GREEN, lw=2.6, label=f"FLAAP 경계층 포함 (상대 RMS {rv[0]:.1f} %)")
ax[0].plot(xs, np.abs(fi), color=BLUE, lw=2.0, ls="--", label=f"FLAAP 비점성 (상대 RMS {ri[0]:.1f} %)")
ax[0].plot(xp, np.abs(rdc), "o", color=GREY, ms=9, mec=INK, mew=0.8, label="풍동 시험 압력 탭 (11점)")
ax[0].set_ylabel("|dCp|  (피치 1도당, 하면 - 상면)", fontsize=13)
ax[0].set_title("비정상 압력 차이의 크기", fontsize=15, loc="left", color=INK)
ax[0].legend(fontsize=11, frameon=False, loc="upper right")
ax[0].text(0.7, 0.095, "뒤쪽 x/c 0.5 ~ 0.9\n차이가 남음", color=ORANGE, fontsize=12, ha="center")
ax[0].text(0.13, 0.025, "앞쪽 x/c 0.4까지\n차이 4 ~ 13 %", color=GREEN, fontsize=12, ha="left")
ax[1].plot(xs, np.angle(fv, deg=True), color=GREEN, lw=2.6, label=f"경계층 포함 (위상 RMS {rv[1]:.1f}도)")
ax[1].plot(xs, np.angle(fi, deg=True), color=BLUE, lw=2.0, ls="--", label=f"비점성 (위상 RMS {ri[1]:.1f}도)")
ax[1].plot(xp, np.angle(rdc, deg=True), "o", color=GREY, ms=9, mec=INK, mew=0.8)
ax[1].set_ylabel("위상 [도]  (양수 = 압력이 피치 운동보다 앞섬)", fontsize=13)
ax[1].set_title("비정상 압력 차이의 위상", fontsize=15, loc="left", color=INK)
ax[1].legend(fontsize=11, frameon=False, loc="upper left")
fig.tight_layout()
out = CASE / "output" / "fig_bscw_dcp_tab863.png"
fig.savefig(out)
print("wrote", out, "viscous", rv, "inviscid", ri)
