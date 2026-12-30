"""Flutter of a wing with a store on a flexible pitch attachment: measured flexibility, masses and flutter points.

Reference (experiment): NASA report NTRS 19640020185 (Young and Ruhlin, 1964), 45 deg swept semispan wing, transonic blowdown tunnel,
M about 0.85: table II (store masses, natural frequencies), table V (flexibility of the wing), table VI (flutter points), figure 1
(store), figure 2 (segment masses).  The flutter dynamic pressure is divided by that of the wing without store, scaled with the
square of its torsion frequency (page 9 of the report).

The model is a Nastran deck with a GENEL flexibility, CONM1 / CONM2 masses, MPC / RBE2 pylon and a CELAS2 pitch spring.
"""
import warnings
from pathlib import Path

import numpy as np
import pytest

from flaap import launcher
from flaap.io.results_txt import read_result

U = """50 25 0 33 29 0 33 46 33 79 54 8 46 13 0 88 38 21
75 71 113 138 138 196 188 258 275 308 329 354 333 467 504 546 542
283 154 400 692 504 783 1038 892 1092 1504 1229 1546 1904 1625 1863 2225
658 683 654 1304 1258 1221 1717 1750 1800 2296 2179 2246 2854 2796 2921
2408 1946 2029 2579 3325 3279 3892 4817 4725 5496 6129 6158 6671 7733
4200 2875 4879 7200 5463 7717 10046 8658 11021 13408 11271 13125 15971
3892 4650 5475 6367 7154 7904 9175 10204 11096 11883 12567 13446
7708 9513 8850 11400 13858 13583 16450 19238 18300 20288 23588
14667 11504 16867 22033 19371 24562 30492 26062 31075 34446
12933 15775 18517 19692 22750 26229 26462 28808 30729
19467 26504 25275 31879 37821 35175 39408 46308
35800 31621 40354 53308 42525 54658 64067
33000 39112 46158 46317 52083 58342
52025 61771 57608 69542 79350
80500 70154 83783 100929
66867 75475 87100
90225 105312
127933"""
Z = np.zeros((18, 18))
for i, ln in enumerate(U.splitlines()):
    r = [float(x) for x in ln.split()]
    assert len(r) == 18 - i, i
    Z[i, i:] = r
Z = (Z + np.triu(Z, 1).T) * 1e-7                                  # ft/lb
TH = np.array([-4, 1, 57, -4, 72, 233, 91, 268, 548, 300, 596, 952, 663, 1100, 1640, 1140, 1540, 2070]) * 1e-5   # rad/lb
XLE = np.array([.66, 1.70, 2.80] + [.66, 1.66, 2.80] * 3 + [.66, 1.97, 3.12] + [.68, 1.68, 2.81]) / 12
XLE[9:12] = np.array([.66, 1.66, 2.80]) / 12
MASS = np.array([31.18, 42.99, 17.03] + [26.18, 34.42, 14.29] * 3 + [26.18, 49.66, 5.64] + [28.72, 38.43, 15.86]) * 1e-5
Y = np.repeat([.5, 1.45, 2.35, 3.25, 4.15, 5.05], 3) / 12
Y[16:] = (4.6 + .48) / 12
X = Y + XLE                                                        # 45 deg sweep

FT, SL, LB = 0.3048, 14.593903, 4.4482216
C = 3.5 / 12; XQ = C / 4; XP = .425 * C; YS = 4.15 / 12
# model: total (m 1e-3, S 1e-5, Ith 1e-5, Iphi 1e-5), store alone (m, S, I), d/c, fs, fw3
T = {  # table II(a), (b); store alone of 7R245, 3R508 and 8F435 is not in the table: values of 6R210 and 8F58
 "2R63": (4.17, 6.42, 5.10, .68, 3.04, -5.95, 4.18, .13, 62.8, 385),
 "7R245": (4.52, 8.09, 5.42, .70, 3.14, -5.36, 4.17, .14, 245., 410), "3R508": (4.65, 9.09, 5.54, .794, 3.14, -5.36, 4.17, .15, 508., 369),
 "11F162": (4.38, -20.98, 9.68, .776, 3.19, -33.36, 8.42, .14, 162., 398),
 "8F435": (4.24, -21.03, 9.72, .852, 3.05, -33.17, 8.36, .13, 435., 399)}
# table VI: M, q psf, rho slug/ft3, V ft/s, flutter Hz, of the F points nearest M 0.85; density and speed of the clean wing follow from q and M (assumed)
EXP = {"2R63": (.837, 880, .0022, 892, 55),
 "7R245": (.834, 1686, .0048, 840, 71), "3R508": (.826, 1333, .0037, 843, 71),
 "11F162": (.850, 1225, .0031, 884, 62), "8F435": (.840, 1241, .0031, 892, 63),
 "clean": (.847, 1884, .00415, 953, None)}


def f8(x):
    s = f"{x:.6g}"
    for n in (7, 6, 5, 4, 3, 2):
        s = f"{x:.{n}e}"
        m, e = s.split("e")
        s = f"{m}{int(e):+d}"
        if len(s) <= 8:
            return s
    raise ValueError(x)


def card(name, *f):
    f = ["" if a is None else a if isinstance(a, str) else str(a) if isinstance(a, int) else f8(a) for a in f]
    out = f"{name:<8}" + "".join(f"{a:<8}" for a in f[:8]) + "\n"
    for k in range(8, len(f), 8):
        out += f"{'+':<8}" + "".join(f"{a:<8}" for a in f[k:k + 8]) + "\n"
    return out


def flex(eps=1e-6):
    L = np.sqrt(MASS)
    w, v = np.linalg.eigh(L[:, None] * Z * L)
    v = v[:, w > 0] * np.sqrt(w[w > 0])
    return (v @ v.T) / L[:, None] / L + eps * np.eye(18)


def gen(name, folder, *, inner=True, nc=10, ns=16, opts="", fscale=1.0, M=None, rho=None, body=None):
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    y0 = 1.5 / 12 if inner else 0.
    ZZ = flex() * FT / LB / fscale
    d = "SOL 103\nCEND\nSPC = 1\nMETHOD = 1\nBEGIN BULK\n" + card("EIGRL", 1, None, None, 9)
    for i in range(18):
        d += card("GRID", i + 1, None, X[i] * FT, (Y[i] + y0) * FT, 0., None, "12456") + card("CONM2", 100 + i, i + 1, None, MASS[i] * SL)
    n = 200
    for y in ((-1.5, -.75, 0.) if inner else (0.,)):
        for a in (0, .33, .67, 1.):
            n += 1; d += card("GRID", n, None, (y / 12 + a * C) * FT, (y / 12 + y0) * FT, 0., None, "123456")
    ui = [a for i in range(18) for a in (i + 1, 3)]
    f = [900, None] + ui
    f += [None] * (-len(f) % 8) + ["Z"] + [ZZ[i, j] for i in range(18) for j in range(i, 18)]
    d += card("GENEL", *f)
    if name != "clean":
        m, St, I, Ip, ms, Ss, Is, dc, fs, _ = T[name]
        m, ms = m * 1e-3, ms * 1e-3; St, I, Ip, Ss, Is = (a * 1e-5 for a in (St, I, Ip, Ss, Is))
        dz = dc * C; xs = Ss / ms                                  # store c.g. from the quarter chord
        Ic = Is - ms * (xs ** 2 + dz ** 2); ex = XQ + xs - XP
        Ia = Ic + ms * ex ** 2                                     # about the pitch axis
        kp = Ia * (2 * np.pi * fs) ** 2
        x0 = YS + XP                                               # pitch axis, at the wing plane (grid 50) and at the store (51)
        d += card("GRID", 50, None, x0 * FT, (YS + y0) * FT, 0., None, "126") + card("GRID", 51, None, x0 * FT, (YS + y0) * FT, -dz * FT) \
            + card("GRID", 52, None, x0 * FT, (YS + y0) * FT, -dz * FT)
        x13, x15 = X[12], X[14]; b = x15 - x13                     # pylon: straight line through points 13 and 15
        t = (x0 - x13) / b
        d += card("MPC", 2, 50, 3, 1., 13, 3, t - 1., None, None, 15, 3, -t)
        d += card("MPC", 2, 50, 5, 1., 15, 3, 1 / b / FT, None, None, 13, 3, -1 / b / FT)     # ry = -dw/dx
        # roll: dw/dy at constant x = dw/dy along the sweep - dw/dx dx/dy
        dy = Y[16] - Y[10]; s = (X[16] - X[10]) / dy; e = 1 / dy / FT
        d += card("MPC", 2, 50, 4, 1., 17, 3, -e, None, None, 11, 3, e, 15, 3, s / b / FT, None, None, 13, 3, -s / b / FT)
        d += card("RBE2", 60, 50, "123456", 52)
        d += card("RBE2", 61, 52, "12346", 51) + card("CELAS2", 62, kp * LB * FT, 52, 5, 51, 5)
        # rest = (store + pylon) - store, about the point of grid 50 (CONM1: 6 x 6)
        mp = m - ms; Sp = (St - Ss) - mp * (XP - XQ)
        Ip5 = (I - Is) - 2 * (XP - XQ) * (St - Ss) + mp * (XP - XQ) ** 2
        Ip4 = max(Ip - ms * dz ** 2, 1e-8)
        d += card("CONM1", 63, 50, None, mp * SL, 0., mp * SL, 0., 0., mp * SL, 0., 0., 0., Ip4 * SL * FT ** 2, 0., 0., -Sp * SL * FT,
                  0., Ip5 * SL * FT ** 2, 0., 0., 0., 0., 0., 1e-9)
        d += card("CONM2", 64, 51, None, ms * SL, ex * FT, 0., 0., None, 1e-9, None, Ic * SL * FT ** 2, None, None, 1e-9)
    d += card("SPC1", 1, "123456", 201) + "ENDDATA\n"
    if name != "clean":
        d = d.replace("SPC = 1\n", "SPC = 1\nMPC = 2\n")
    (folder / "deck.bdf").write_text(d)
    M0, q, r, V, _ = EXP[name]; M = M or M0; r = rho or r; r *= SL / FT ** 3
    si = lambda *a: ", ".join(f"{x * FT:.6g}" for x in a)          # noqa: E731
    h = 1.5 / 12; se = 5.5 / 12
    cfg = f"""model flutter
mode pk
structure nastran
structure_file deck.bdf
nmodes 7
damping 0.004
mach {M}
density {r:.6g}
symmetry symmetric
surface1 wing, {si(0, y0, 0, C, se, se + y0, 0, C)}, {nc}, {ns}
""" + (f"surface2 inner, {si(-h, 0, 0, C, 0, h, 0, C)}, {nc}, 4\nattach1 none, inner\n" if inner else "") + """velocities 60, 520, 93
kmax 1.5
nk 16
plots false
""" + opts
    if body and name != "clean":
        cyl = 5.85 if "R" in name else 4.53; nose = 3.39 if name == "4R84" else 3.43      # in, figure 1(b), (c)
        r = .3125; L = cyl + 1.09; i = lambda *a: ", ".join(f"{x * .0254:.6g}" for x in a)  # noqa: E731
        zb = {"3R508": .5, "12F349": .48}.get(name, .44)
        cfg += f"body1 store, {i((YS + XP) * 12 - nose - .545, (YS + y0) * 12, -zb, L, r)}, cylinder, 51\n"
        cfg += f"body_sections1 profile, {i(0, 0, .545, r, .545 + cyl, r, L, 0)}\nbody_method {body}\n"
    p = folder / "c.txt"; p.write_text(cfg)
    return p


MODES = {"2R63": (29.8, 56.2), "7R245": (30.8, 112.), "3R508": (26.6, 102.), "11F162": (31.2, 73.7), "8F435": (32.1, 80.)}    # table II(b)
PSF = 47.880259


def run(name, tmp_path, **kw):
    p = gen(name, tmp_path / (name + kw.get("body", "")), nc=6, ns=9, **kw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        launcher.run_config(str(p), output_dir=str(p.parent / "out"), verbose=False)
    r = read_result(str(p.parent / "out" / "results.txt"))["summary"]
    b = r["flutter_pk_boundary"]
    qw = 1884. * (380. / 375.) ** 2                                # the flexibility is that of wing 10 (torsion 380 Hz)
    return np.array(r["frequencies_hz"]), b["q"] / PSF / qw, b["f_hz"]


def test_wing_without_store(tmp_path):
    f, q, _ = run("clean", tmp_path)
    assert f[:3] == pytest.approx([44.3, 252., 380.], rel=.05)     # figure 3, wing 10
    assert q == pytest.approx(1., abs=.07)


@pytest.mark.parametrize("name", ["7R245", "3R508", "11F162", "8F435"])
def test_stiff_attachment(name, tmp_path):
    f, q, ff = run(name, tmp_path)
    _, qe, _, _, fe = EXP[name]
    assert f[:2] == pytest.approx(MODES[name], rel=.09)
    assert q == pytest.approx(qe / (1884. * (T[name][9] / 375.) ** 2), rel=.12)
    assert ff == pytest.approx(fe, rel=.08)


def test_soft_attachment_needs_the_air_load_of_the_store(tmp_path):
    """The moment of the air on the store is as large as that of its soft spring: without it the flutter q is far too high."""
    qe = EXP["2R63"][1] / (1884. * (T["2R63"][9] / 375.) ** 2)
    f, q0, _ = run("2R63", tmp_path)
    assert f[:2] == pytest.approx(MODES["2R63"], rel=.05)
    _, q1, f1 = run("2R63", tmp_path, body="slender")
    assert q0 / qe > 1.3
    assert abs(q1 / qe - 1.) < .27 and f1 == pytest.approx(EXP["2R63"][4], rel=.16)
