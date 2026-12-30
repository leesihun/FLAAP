"""Case 03: FLAAP static solution + element stresses (model modal, mode static) against MSC Nastran.

Reads the FLAAP run folders in ../output (static.txt, element_stress.txt) and the MSC Nastran results:
  CoFE 002 / 003: static.f06 tables (displacements, CBAR / CBEAM forces and stresses, external work), with line numbers
  CoFE 001 / 004: static.h5 (displacements, rod stresses and forces; the .f06 has only the PLOT requests) and the
                  external work of static.f06
  HA144C plate:   ha144c_plate/reference_ha144c.txt (copied from the MSC Aeroelastic User's Guide by
                  extract_ha144c_reference.py)
Writes ../output/comparison_static.txt and ../output/comparison_static.png.  Computes no FLAAP result itself except the
GRAV load vector of the HA144C deck (flaap.io.nastran_fe, the function the route uses), which the route does not write.

usage (repo root, after the runs):  python -I -X utf8 validation/03_static_stress_fe_vs_nastran/input/compare_static.py
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(CASE, "..", ".."))
sys.path.insert(0, REPO)
from flaap.io.results_txt import read_result  # noqa: E402

OUT = os.path.join(CASE, "output")
LS, MS = 0.0254, 175.126835                     # in_lbf_s factors of flaap.launcher.specs.UNIT_SYSTEMS
FS = MS / LS                                    # Pa per psi
lines_out = []


def say(s=""):
    print(s)
    lines_out.append(s)


def flaap(run):
    st = read_result(os.path.join(OUT, run, "static.txt"))
    es = read_result(os.path.join(OUT, run, "element_stress.txt"))
    return st, es


def rel(a, b):
    """largest |a - b| over the largest |b| (both arrays)"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.abs(a - b).max() / np.abs(b).max())


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def f06_work(path):
    txt = open(path, encoding="latin-1").read().splitlines()
    for i, ln in enumerate(txt):
        if "EXTERNAL WORK" in ln:
            out, j = [], i + 1
            while j < len(txt) and re.match(r"\s+\d+\s+\S+\s+\S+\s*$", txt[j]):
                out.append((float(txt[j].split()[2]), j + 1))
                j += 1
            return out
    raise ValueError("no EXTERNAL WORK in " + path)


def f06_tables(path):
    """displacements, bar stresses / forces, beam stresses / forces of a .f06 with (1-based) line numbers"""
    txt = open(path, encoding="latin-1").read().splitlines()
    disp, bars, barf, beams, beamf, ln_ = {}, {}, {}, {}, {}, {}
    i = 0
    while i < len(txt):
        s = txt[i]
        if "D I S P L A C E M E N T   V E C T O R" in s:
            i += 3
            a = i
            while i < len(txt) and re.match(r"\s+\d+\s+G\s", txt[i]):
                p = txt[i].split()
                disp[int(p[0])] = np.array([float(x) for x in p[2:8]])
                i += 1
            ln_["disp"] = (a + 1, i)
            continue
        if "F O R C E S   I N   B A R" in s:
            i += 3
            a = i
            while i < len(txt) and re.match(r"\s+\d+\s+\S", txt[i]) and not txt[i].startswith("1"):
                p = txt[i].split()
                barf[int(p[0])] = [float(x) for x in p[1:9]]      # M1A M2A M1B M2B V1 V2 N T
                i += 1
            ln_["barf"] = (a + 1, i)
            continue
        if "S T R E S S E S   I N   B A R" in s:
            i += 3
            a = i
            while i + 1 < len(txt) and re.match(r"0\s+\d+\s", txt[i]):
                p, q = txt[i][1:].split(), txt[i + 1].split()
                bars[int(p[0])] = dict(axial=float(p[5]), samax=float(p[6]), samin=float(p[7]),
                                       sbmax=float(q[4]), sbmin=float(q[5]),
                                       sa=[float(x) for x in p[1:5]], sb=[float(x) for x in q[0:4]])
                i += 2
            ln_["bars"] = (a + 1, i)
            continue
        if "S T R E S S E S   I N   B E A M" in s or "F O R C E S   I N   B E A M" in s:
            tgt = beams if "S T R E S S" in s else beamf
            key = "beams" if tgt is beams else "beamf"
            i += 3
            a, eid = i, None
            while i < len(txt):
                m = re.match(r"0\s+(\d+)\s*$", txt[i])
                if m:
                    eid = int(m.group(1))
                    tgt[eid] = []
                    i += 1
                    continue
                if eid and re.match(r"\s+\d+\s+\d+\.\d+\s", txt[i]):
                    tgt[eid].append([float(x) for x in txt[i].split()[2:8]])
                    i += 1
                    continue
                break
            ln_[key] = (a + 1, i)
            continue
        i += 1
    return disp, bars, barf, beams, beamf, ln_


summary = []           # (deck, quantity, largest relative difference, source)
fig_data = {}

say("Case 03: FLAAP static solution and element stresses (model modal, mode static) vs MSC Nastran")
say("relative difference = largest |FLAAP - Nastran| / largest |Nastran| over the compared set, unless said otherwise")
say("")

# ------------------------------------------------------------------ CoFE 002 / 003 (f06 tables)
for tag, run, folder, kind in (("CoFE 003 (5 CBAR)", "cofe003_bar", "cofe_003_svanberg_bar", "bar"),
                               ("CoFE 002 (5 CBEAM)", "cofe002_beam", "cofe_002_svanberg_beam", "beam")):
    f06 = os.path.join(HERE, folder, "static.f06")
    disp, bars, barf, beams, beamf, L = f06_tables(f06)
    st, es = flaap(run)
    u = {r["grid"]: np.array([r[c] for c in ("t1", "t2", "t3", "r1", "r2", "r3")], float) for r in st["displacements"]}
    g = sorted(disp)
    R, M = np.array([disp[k] for k in g]), np.array([u[k] for k in g])
    say(f"== {tag}, SUBCASE 1, tip FORCE (deck units, units si = no conversion)")
    say(f"  displacements {len(g)} grids x 6: tip T3 FLAAP {M[-1, 2]:.7g} / Nastran {R[-1, 2]:.7g}; R2 {M[-1, 4]:.7g} / "
        f"{R[-1, 4]:.7g}; largest |diff| / largest |ref| = {rel(M, R):.2e}  (static.f06 l.{L['disp'][0]}-{L['disp'][1]})")
    summary.append((tag, "displacements (36 values)", rel(M, R), f"static.f06 l.{L['disp'][0]}-{L['disp'][1]}"))
    fl = {r["element"]: r for r in es["bars"]}
    if kind == "bar":
        ref_max = np.array([max(bars[e]["samax"], bars[e]["sbmax"]) for e in sorted(bars)])
        ref_min = np.array([min(bars[e]["samin"], bars[e]["sbmin"]) for e in sorted(bars)])
        ref_ax = np.array([bars[e]["axial"] for e in sorted(bars)])
        src = f"static.f06 l.{L['bars'][0]}-{L['bars'][1]}"
        fx = sorted(bars)
    else:
        ref_max = np.array([max(x[4] for x in beams[e]) for e in sorted(beams)])
        ref_min = np.array([min(x[5] for x in beams[e]) for e in sorted(beams)])
        ref_ax = np.array([beamf[e][0][4] for e in sorted(beamf)]) / 15000.0     # axial force / A (PBEAM A 15000)
        src = f"static.f06 l.{L['beams'][0]}-{L['beams'][1]}"
        fx = sorted(beams)
    smax = np.array([fl[e]["stress_max"] for e in fx])
    smin = np.array([fl[e]["stress_min"] for e in fx])
    sax = np.array([fl[e]["axial_stress"] for e in fx])
    say(f"  stresses, 5 elements: max fibre over both ends e1 FLAAP {smax[0]:.7g} / Nastran {ref_max[0]:.7g}, "
        f"rel {rel(smax, ref_max):.2e}; min fibre e1 {smin[0]:.7g} / {ref_min[0]:.7g}, rel {rel(smin, ref_min):.2e}; "
        f"axial {sax[0]:.7g} / {ref_ax[0]:.7g}, rel {rel(sax, ref_ax):.2e}  ({src})")
    summary.append((tag, "axial stress" if kind == "bar" else "axial stress (= f06 AXIAL FORCE / A)", rel(sax, ref_ax),
                    src if kind == "bar" else f"static.f06 l.{L['beamf'][0]}-{L['beamf'][1]}"))
    # per-end stresses: SA-MAX SA-MIN SB-MAX SB-MIN (CBAR) / S-MAX S-MIN at end A and B (CBEAM), and the four
    # recovery points C D E F of each end: CBAR SA1..SA4 / SB1..SB4 are the bending part (FLAAP sa_k - axial_stress),
    # CBEAM SXC..SXF include the axial stress (= FLAAP sa_k)
    if kind == "bar":
        ref_end = np.array([[bars[e]["samax"], bars[e]["samin"], bars[e]["sbmax"], bars[e]["sbmin"]] for e in fx])
        ref_pt = np.array([bars[e]["sa"] + bars[e]["sb"] for e in fx])
        my_pt = np.array([[fl[e][f"s{t}{k}"] - fl[e]["axial_stress"] for t in "ab" for k in range(1, 5)] for e in fx])
        lab_pt = "SA1-SA4, SB1-SB4 (bending part = FLAAP sa_k - axial_stress)"
    else:
        ref_end = np.array([[beams[e][0][4], beams[e][0][5], beams[e][1][4], beams[e][1][5]] for e in fx])
        ref_pt = np.array([beams[e][0][:4] + beams[e][1][:4] for e in fx])
        my_pt = np.array([[fl[e][f"s{t}{k}"] for t in "ab" for k in range(1, 5)] for e in fx])
        lab_pt = "SXC-SXF at end A and B (= FLAAP sa1-sa4, sb1-sb4)"
    my_end = np.array([[fl[e][c] for c in ("sa_max", "sa_min", "sb_max", "sb_min")] for e in fx])
    say(f"  end stresses SA-MAX SA-MIN SB-MAX SB-MIN, 5 elements x 4: e1 FLAAP {my_end[0].tolist()} / Nastran "
        f"{ref_end[0].tolist()}; rel {rel(my_end, ref_end):.2e}  ({src})")
    say(f"  recovery points C D E F, both ends, 5 elements x 8 ({lab_pt}): e1 end A FLAAP {my_pt[0, :4].tolist()} / "
        f"Nastran {ref_pt[0, :4].tolist()}; rel {rel(my_pt, ref_pt):.2e}")
    summary.append((tag, "end stresses SA/SB max and min (5 x 4)", rel(my_end, ref_end), src))
    summary.append((tag, "stresses at C D E F, both ends (5 x 8)", rel(my_pt, ref_pt), src))
    # end forces: f06 bar M1A M2A M1B M2B V1 V2 N T; beam per end M1 M2 V1 V2 N T
    if kind == "bar":
        ref = np.array([barf[e] for e in fx])
        srcf = f"static.f06 l.{L['barf'][0]}-{L['barf'][1]}"
    else:
        ref = np.array([[beamf[e][0][0], beamf[e][0][1], beamf[e][1][0], beamf[e][1][1], beamf[e][0][2], beamf[e][0][3],
                         beamf[e][0][4], beamf[e][0][5]] for e in fx])
        srcf = f"static.f06 l.{L['beamf'][0]}-{L['beamf'][1]}"
    mine = np.array([[fl[e][c] for c in ("moment_1a", "moment_2a", "moment_1b", "moment_2b", "shear_1", "shear_2",
                                         "axial_force", "torque")] for e in fx])
    say(f"  end forces: shears V1 V2, axial force, torque rel {rel(mine[:, 4:], ref[:, 4:]):.2e}; end moments "
        f"M1A M2A M1B M2B as printed: FLAAP e1 {mine[0, :4].tolist()} / Nastran {ref[0, :4].tolist()}, "
        f"rel {rel(mine[:, :4], ref[:, :4]):.2e}  ({srcf})")
    summary.append((tag, "shear, axial force, torque at the ends", rel(mine[:, 4:], ref[:, 4:]), srcf))
    summary.append((tag, "end bending moments M1A M2A M1B M2B", rel(mine[:, :4], ref[:, :4]), srcf))
    w = f06_work(f06)
    say(f"  external work FLAAP {st['external_work']:.7g} / Nastran {w[0][0]:.8g} ({pct(st['external_work'], w[0][0]):+.1e} %)"
        f"  (static.f06 l.{w[0][1]})")
    summary.append((tag, "external work", abs(st["external_work"] - w[0][0]) / abs(w[0][0]), f"static.f06 l.{w[0][1]}"))
    fig_data[tag] = (smax, ref_max, smin, ref_min)
    say("")

# ------------------------------------------------------------------ CoFE 001 / 004 (h5 tables)
import h5py  # noqa: E402

for tag, folder, runs in (("CoFE 001 (10 CROD)", "cofe_001_ten_bar_truss", ("cofe001_sc1", "cofe001_sc2")),
                          ("CoFE 004 (72 CROD)", "cofe_004_72_bar_truss", ("cofe004_sc1", "cofe004_sc2"))):
    f = h5py.File(os.path.join(HERE, folder, "static.h5"), "r")
    dom = {int(r["ID"]): int(r["SUBCASE"]) for r in f["NASTRAN/RESULT/DOMAINS"][:]}
    D = f["NASTRAN/RESULT/NODAL/DISPLACEMENT"][:]
    S = f["NASTRAN/RESULT/ELEMENTAL/STRESS/ROD"][:]
    Fo = f["NASTRAN/RESULT/ELEMENTAL/ELEMENT_FORCE/ROD"][:]
    work = f06_work(os.path.join(HERE, folder, "static.f06"))
    for sc, run in zip((1, 2), runs):
        ids = [k for k, v in dom.items() if v == sc]
        st, es = flaap(run)
        d = D[np.isin(D["DOMAIN_ID"], ids)]
        ref = {int(r["ID"]): np.array([r[c] for c in ("X", "Y", "Z", "RX", "RY", "RZ")], float) for r in d}
        u = {r["grid"]: np.array([r[c] for c in ("t1", "t2", "t3", "r1", "r2", "r3")], float) for r in st["displacements"]}
        g = sorted(ref)
        R, M = np.array([ref[k] for k in g])[:, :3], np.array([u[k] for k in g])[:, :3]
        s = S[np.isin(S["DOMAIN_ID"], ids)]
        fo = Fo[np.isin(Fo["DOMAIN_ID"], ids)]
        rs = {int(r["EID"]): float(r["A"]) for r in s}
        rf = {int(r["EID"]): float(r["AF"]) for r in fo}
        fl = {r["element"]: r for r in es["rods"]}
        e = sorted(rs)
        a, b = np.array([rs[k] for k in e]), np.array([fl[k]["axial_stress"] for k in e])
        af, bf = np.array([rf[k] for k in e]), np.array([fl[k]["axial_force"] for k in e])
        i = int(np.argmax(np.abs(a)))
        wk = work[sc - 1]
        say(f"== {tag}, SUBCASE {sc} (deck units)")
        say(f"  displacements {len(g)} grids x 3: largest |T| Nastran {np.abs(R).max():.7g}, rel {rel(M, R):.2e}  "
            f"(static.h5 NASTRAN/RESULT/NODAL/DISPLACEMENT)")
        say(f"  rod axial stress {len(e)} rods: largest Nastran {a[i]:.7g} (element {e[i]}), FLAAP {b[i]:.7g}; rel "
            f"{rel(b, a):.2e}; axial force rel {rel(bf, af):.2e}  (static.h5 ELEMENTAL/STRESS/ROD, ELEMENT_FORCE/ROD)")
        say(f"  external work FLAAP {st['external_work']:.7g} / Nastran {wk[0]:.8g} ({pct(st['external_work'], wk[0]):+.1e} %)"
            f"  (static.f06 l.{wk[1]})")
        summary.append((f"{tag} SC {sc}", f"displacements ({len(g)} grids)", rel(M, R), "static.h5 NODAL/DISPLACEMENT"))
        summary.append((f"{tag} SC {sc}", f"rod axial stress and force ({len(e)} rods)", max(rel(b, a), rel(bf, af)),
                        "static.h5 ELEMENTAL/STRESS/ROD, ELEMENT_FORCE/ROD"))
        summary.append((f"{tag} SC {sc}", "external work", abs(st["external_work"] - wk[0]) / abs(wk[0]),
                        f"static.f06 l.{wk[1]}"))
        fig_data[f"{tag} SC {sc}"] = (b, a)
        say("")

# ------------------------------------------------------------------ HA144C plate (CQUAD4, printed MSC output)
ref = read_result(os.path.join(HERE, "ha144c_plate", "reference_ha144c.txt"))
rd = {r["grid"]: np.array([r[c] for c in ("t1", "t2", "t3", "r1", "r2", "r3")], float) for r in ref["displacements"]}
rq = {(r["element"], r["fibre"]): r for r in ref["quad4_stresses"]}
rf_ = {r["element"]: r for r in ref["quad4_forces"]}
FQ, FM = FS * LS, MS * LS                       # N/m per lbf/in, N per lbf (= N m/m per lbf in/in)
from flaap.io.nastran_fe import read_fe_deck  # noqa: E402

deck = read_fe_deck(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"))
XYZ = None


def ha144c(run):
    st, es = flaap(run)
    u = {r["grid"]: np.array([r[c] for c in ("t1", "t2", "t3", "r1", "r2", "r3")], float) / np.r_[[LS] * 3, [1.0] * 3]
         for r in st["displacements"]}
    sh = {r["element"]: r for r in es["shells"]}
    return st, u, sh


# element frames: FLAAP (code of 2026-12-23) writes the shell table in the MSC convention: element x = bisector of the
# diagonals G1->G3 and G4->G2 (QRG CQUAD4), z = normal, M = -integral sigma z dz.  Everything is compared as written.
grid_xyz = {}
for ln in open(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"), encoding="ascii"):
    if ln.startswith("GRID,"):
        p = ln.strip().split(",")
        grid_xyz[int(p[1])] = np.array([float(p[3]), float(p[4]), float(p[5])])
conn = {}
for ln in open(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"), encoding="ascii"):
    if ln.startswith("CQUAD4,"):
        p = ln.strip().split(",")
        conn[int(p[1])] = [int(x) for x in p[3:7]]


def axes(e):
    """element x, y axes (global vectors) of the MSC / FLAAP shell table: x = bisector of the diagonals"""
    X = [grid_xyz[g] for g in conn[e]]
    n = np.cross(X[2] - X[0], X[3] - X[1])
    n /= np.linalg.norm(n)
    d1 = (X[2] - X[0]) / np.linalg.norm(X[2] - X[0])
    d2 = (X[1] - X[3]) / np.linalg.norm(X[1] - X[3])
    ex = d1 + d2
    ex /= np.linalg.norm(ex)
    return ex, np.cross(n, ex)


def cut_length(e, yc):
    """length of the line y = yc inside the element polygon (the element's chordwise extent at that span position)"""
    X = np.array([grid_xyz[g] for g in conn[e]])
    xs = []
    for i in range(4):
        a, b = X[i], X[(i + 1) % 4]
        if (a[1] - yc) * (b[1] - yc) < 0:
            xs.append(a[0] + (yc - a[1]) / (b[1] - a[1]) * (b[0] - a[0]))
    return abs(xs[0] - xs[1]) if len(xs) == 2 else 0.0


grids = sorted(rd)
REF = np.array([rd[g] for g in grids])
bev = [e for e in range(1, 29) if e <= 7 or e >= 22]
inner = [e for e in range(8, 22)]
say("== HA144C plate (28 CQUAD4, 2 RBAR, lb-in-s), TRIMF elastic loads of trim case 1 (SOL 144 SUBCASE 1, q 2.0 psi)")
say("   reference: MSC Aeroelastic User's Guide 2023.1, Listing 7-12, PDF p.289 (displacements), p.290 (QUAD4 stresses);")
say("   loads: Listing 7-13 set 3, PDF p.291-292; the guide (PDF p.279) says SOL 101 with these loads gives the same output.")
say("   FLAAP shell table is written in the MSC element axes (x = bisector of the diagonals) and sign (M = -integral sigma z dz);")
say("   stresses, N, M, Q are compared as written, no rotation and no sign change")
ha = {}
for run, label in (("ha144c_trimf", "FLAAP (corner thickness mean = default)"),
                   ("ha144c_trimf_interp", "SENSITIVITY nastran_corner_thickness interp (not the result)")):
    st, u, sh = ha144c(run)
    M = np.array([u[g] for g in grids])
    vm = {}
    comp = {}
    for e in range(1, 29):
        r = sh[e]
        for fib, face in ((1, "bottom"), (2, "top")):
            sx, sy, txy = (r[f"{c}_{face}"] / FS for c in ("sx", "sy", "txy"))
            comp[(e, fib)] = np.array([sx, sy, txy])
            vm[(e, fib)] = r[f"von_mises_{face}"] / FS
    vmf = np.array([vm[(e, 1)] for e in range(1, 29)])
    vmr = np.array([rq[(e, 1)]["von_mises"] for e in range(1, 29)])
    d_vm = pct(vmf, vmr)
    cf = np.array([comp[(e, 1)] for e in range(1, 29)])
    cr = np.array([[rq[(e, 1)][c] for c in ("sx", "sy", "txy")] for e in range(1, 29)])
    say(f"-- {label}")
    say(f"  T3 grid 40 (tip, trailing edge) FLAAP {M[-1, 2]:.5f} in / MSC {REF[-1, 2]:.6f} in ({pct(M[-1, 2], REF[-1, 2]):+.2f} %)")
    say(f"  T3 grid 8 (tip, leading edge) FLAAP {u[8][2]:.5f} / MSC {rd[8][2]:.6f} ({pct(u[8][2], rd[8][2]):+.2f} %)")
    say(f"  T3, 40 grids: rel {rel(M[:, 2], REF[:, 2]):.2e}; R1 rel {rel(M[:, 3], REF[:, 3]):.2e}; R2 rel {rel(M[:, 4], REF[:, 4]):.2e}")
    say(f"  von Mises (fibre 1; fibre 2 is the same with sign-reversed components): element 15 (largest) FLAAP "
        f"{vmf[14]:.0f} psi / MSC {vmr[14]:.0f} psi ({d_vm[14]:+.2f} %)")
    say(f"  von Mises per element, interior elements 8-21 (constant T 0.041): {d_vm[7:21].min():+.1f} to {d_vm[7:21].max():+.1f} %")
    say(f"  von Mises per element, bevelled LE / TE elements 1-7, 22-28: {np.r_[d_vm[:7], d_vm[21:]].min():+.1f} to "
        f"{np.r_[d_vm[:7], d_vm[21:]].max():+.1f} %")
    say(f"  von Mises over all 28 elements: largest |diff| / largest MSC value {rel(vmf, vmr) * 100:.2f} %")
    for j, c in enumerate(("normal-x", "normal-y", "shear-xy")):
        say(f"  {c} (as written), 28 elements: largest |diff| / largest |MSC {c}| = {rel(cf[:, j], cr[:, j]) * 100:.2f} %"
            f"; element 15 FLAAP {cf[14, j]:.0f} / MSC {cr[14, j]:.0f}")
    say("  element  vm_FLAAP  vm_MSC  diff%   sx_FLAAP  sx_MSC   sy_FLAAP  sy_MSC   txy_FLAAP  txy_MSC   (fibre 1, psi)")
    for e in range(1, 29):
        say(f"  {e:6d}  {vmf[e - 1]:8.0f}  {vmr[e - 1]:8.0f}  {d_vm[e - 1]:+6.2f}  {cf[e - 1, 0]:8.0f}  {cr[e - 1, 0]:8.0f}  "
            f"{cf[e - 1, 1]:8.0f}  {cr[e - 1, 1]:8.0f}  {cf[e - 1, 2]:8.0f}  {cr[e - 1, 2]:8.0f}")
    # transverse shear forces Qx Qy and bending moments Mx My Mxy, as written (same axes and sign as the MSC table)
    qf = np.array([[sh[e]["Qx"] / FQ, sh[e]["Qy"] / FQ] for e in range(1, 29)])
    mf = np.array([[sh[e][c] / FM for c in ("Mx", "My", "Mxy")] for e in range(1, 29)])
    qr = np.array([[rf_[e]["qx"], rf_[e]["qy"]] for e in range(1, 29)])
    mr = np.array([[rf_[e][c] for c in ("mx", "my", "mxy")] for e in range(1, 29)])
    dm = np.abs(mf - mr) / np.abs(mr).max(axis=0) * 100
    say(f"  bending moments MX MY MXY, 28 elements, as written: largest |diff| / largest |MSC| = "
        f"{dm[:, 0].max():.2f} / {dm[:, 1].max():.2f} / {dm[:, 2].max():.2f} %; interior elements 8-21 "
        f"{dm[7:21, 0].max():.2f} / {dm[7:21, 1].max():.2f} / {dm[7:21, 2].max():.2f} %; element 15 MX FLAAP {mf[14, 0]:+.3f} / "
        f"MSC {mr[14, 0]:+.3f} lbf in/in  (Guide PDF p.289)")
    for j, c in enumerate(("QX", "QY")):
        d = np.abs(qf[:, j] - qr[:, j]) / np.abs(qr[:, j]).max() * 100
        say(f"  transverse shear {c}, 28 elements: largest |diff| / largest |MSC {c}| = {d.max():.1f} %; "
            f"interior elements 8-21 {d[7:21].min():.1f} to {d[7:21].max():.1f} %; element 8 FLAAP {qf[7, j]:+.3f} / MSC "
            f"{qr[7, j]:+.3f}, element 15 {qf[14, j]:+.3f} / {qr[14, j]:+.3f} lbf/in  (Guide PDF p.289-290)")
    say("  element  QX_FLAAP  QX_MSC   QY_FLAAP  QY_MSC   MX_FLAAP  MX_MSC   MY_FLAAP  MY_MSC   MXY_FLAAP MXY_MSC")
    for e in range(1, 29):
        say(f"  {e:6d}  {qf[e - 1, 0]:+8.3f}  {qr[e - 1, 0]:+8.3f}  {qf[e - 1, 1]:+8.3f}  {qr[e - 1, 1]:+8.3f}  "
            f"{mf[e - 1, 0]:+8.3f}  {mr[e - 1, 0]:+8.3f}  {mf[e - 1, 1]:+8.3f}  {mr[e - 1, 1]:+8.3f}  "
            f"{mf[e - 1, 2]:+8.3f}  {mr[e - 1, 2]:+8.3f}")
    ha[run] = dict(M=M, vmf=vmf, vmr=vmr, d_vm=d_vm, st=st, cf=cf, cr=cr, qf=qf, qr=qr, mf=mf, mr=mr)
    say("")
h = ha["ha144c_trimf"]
summary.append(("HA144C plate (CQUAD4)", "T3 at grid 40 (tip)", abs(pct(h["M"][-1, 2], REF[-1, 2])) / 100, "Guide PDF p.289"))
summary.append(("HA144C plate (CQUAD4)", "T3, 40 grids", rel(h["M"][:, 2], REF[:, 2]), "Guide PDF p.289"))
summary.append(("HA144C plate (CQUAD4)", "von Mises element 15 (largest)", abs(h["d_vm"][14]) / 100, "Guide PDF p.290"))
summary.append(("HA144C plate (CQUAD4)", "von Mises, 28 elements", rel(h["vmf"], h["vmr"]), "Guide PDF p.290"))
summary.append(("HA144C plate (CQUAD4)", "normal-x / normal-y / shear-xy, 28 elements",
                max(rel(h["cf"][:, j], h["cr"][:, j]) for j in range(3)), "Guide PDF p.290"))
for j, c in enumerate(("MX", "MY", "MXY")):
    summary.append(("HA144C plate (CQUAD4)", f"bending moment {c}, 28 elements", rel(h["mf"][:, j], h["mr"][:, j]),
                    "Guide PDF p.289-290"))
summary.append(("HA144C plate (CQUAD4)", "transverse shear QX, 28 elements", rel(h["qf"][:, 0], h["qr"][:, 0]),
                "Guide PDF p.289-290"))
summary.append(("HA144C plate (CQUAD4)", "transverse shear QY, 28 elements", rel(h["qf"][:, 1], h["qr"][:, 1]),
                "Guide PDF p.289-290"))

# GRAV through LOAD 30 (coupled mass, WTMASS): FLAAP load resultant (route) and nodal loads (library) vs the guide
st_g, _, _ = ha144c("ha144c_grav")
fz = st_g["load_resultant"][2] / (MS * LS)                       # N -> lbf
cz = ref["cz_rigid_applied"] * ref["q_psi"] * ref["area_in2"]
from flaap.io.nastran_fe import build_nastran_fe  # noqa: E402

fe = build_nastran_fe(deck, spc=1, stress=False)
F = fe.load_vector(30).reshape(-1, 6)
fe_i = build_nastran_fe(deck, spc=1, stress=False, corner_thickness="interp")
F_i = fe_i.load_vector(30).reshape(-1, 6)
ids = list(map(int, fe.node_ids))
aero = {g for (sid, g) in [(int(c[1]), int(c[2])) for c in
                           (ln.strip().split(",") for ln in open(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"),
                                                                 encoding="ascii") if ln.startswith("FORCE,2,"))]}
def nfloat(s):
    """Nastran real with a short exponent (-6.980-5)"""
    s = s.strip().upper()
    if "E" not in s:
        s = s[0] + re.sub(r"([0-9.])([-+])", r"\1E\2", s[1:])
    return float(s)


set1 = {int(c[2]): nfloat(c[7])
        for c in (ln.strip().split(",") for ln in open(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"), encoding="ascii")
                  if ln.startswith("FORCE,1,"))}
gr = [g for g in sorted(set1) if g not in aero]
fa = np.array([F[ids.index(g), 2] for g in gr])
fi = np.array([F_i[ids.index(g), 2] for g in gr])
fr = np.array([set1[g] for g in gr])
dd, di = pct(fa, fr), pct(fi, fr)
root = sum(set1[g] for g in (9, 17, 25))
say("== HA144C plate, 1 g gravity (GRAV 10 through LOAD 30, PARAM WTMASS, PARAM COUPMASS 1)")
say(f"  weight Fz: FLAAP static.txt load_resultant {fz:.6f} lbf (all 40 grids).  MSC: RIGID-APPLIED CZ x q x S = "
    f"{ref['cz_rigid_applied']} x {ref['q_psi']} x {ref['area_in2']} = {cz:.6f} lbf (Guide PDF p.286), which leaves out "
    f"the loads on the root grids 9, 17, 25 (held by the support; Listing 7-13 set 1: {root:.4e} lbf, PDF p.291) -> "
    f"MSC total {cz + root:.6f} lbf, FLAAP {pct(fz, cz + root):+.3f} %")
say(f"  nodal gravity forces at the {len(gr)} grids without aerodynamic load (TRIMF set 1 = pure gravity there), FLAAP "
    f"load vector of LOAD 30 vs Listing 7-13 set 1 (4 printed digits, PDF p.291):")
say(f"    FLAAP default (corner thickness mean): {dd.min():+.3f} to {dd.max():+.3f} %;  sensitivity interp: "
    f"{di.min():+.3f} to {di.max():+.3f} %")
for g, a, b, c in zip(gr, fa, fr, fi):
    say(f"    grid {g:3d}  FLAAP {a: .5e}  MSC {b: .4e}  ({pct(a, b):+8.3f} %)   interp {c: .5e} ({pct(c, b):+.3f} %)")
summary.append(("HA144C plate, 1 g", "weight Fz (GRAV + LOAD), all grids", abs(pct(fz, cz + root)) / 100,
                "Guide PDF p.286, p.291"))
summary.append(("HA144C plate, 1 g", f"nodal gravity forces ({len(gr)} grids), default", np.abs(dd).max() / 100,
                "Guide PDF p.291"))
summary.append(("HA144C plate, 1 g", f"nodal gravity forces ({len(gr)} grids), interp", np.abs(di).max() / 100,
                "Guide PDF p.291"))
say("")

# equilibrium of the chordwise cuts: sum over the cut of Q . n_cut x cut length (n_cut = spanwise normal y; the element x axis
# is the bisector of the diagonals, not the chordwise direction, so Q is first turned into global axes) against the FORCE set 3
# load outboard of the cut (cut at the mean y of the 4 elements of the strip).  FLAAP and MSC Q use the same element axes.
set3 = {int(c[2]): nfloat(c[7])
        for c in (ln.strip().split(",") for ln in open(os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf"), encoding="ascii")
                  if ln.startswith("FORCE,3,"))}
say("== HA144C plate, equilibrium of the chordwise cuts: -sum over 4 elements of (Q . y) x cut length, lbf")
say("   vs the TRIMF load (FORCE set 3) on the grids outboard of the cut (cut at the strip's mean y)")
_, _, sh0 = ha144c("ha144c_trimf")
strip_f, strip_m = [], []
for row in range(7):
    els = [1 + row, 8 + row, 15 + row, 22 + row]
    ycut = np.mean([np.mean([grid_xyz[g_][1] for g_ in conn[e]]) for e in els])
    out = sum(f for g_, f in set3.items() if grid_xyz[g_][1] > ycut + 1e-9)
    sf = sm = 0.0
    for e in els:
        ex, ey = axes(e)
        w = cut_length(e, ycut)
        sf += (sh0[e]["Qx"] / FQ * ex[1] + sh0[e]["Qy"] / FQ * ey[1]) * w
        sm += (rf_[e]["qx"] * ex[1] + rf_[e]["qy"] * ey[1]) * w
    strip_f.append(pct(-sf, out))
    strip_m.append(pct(-sm, out))
    say(f"  strip {row + 1}: y {ycut:.3f} in, load outboard {out:+.4f};  FLAAP {-sf:+.4f} ({strip_f[-1]:+.1f} %), "
        f"MSC {-sm:+.4f} ({strip_m[-1]:+.1f} %)")
say(f"  FLAAP strips 1-7: {' / '.join(f'{v:+.1f}' for v in strip_f)} %;  MSC: {' / '.join(f'{v:+.1f}' for v in strip_m)} %")
say("")

# ------------------------------------------------------------------ analytic sub-item (lowest reference level)
P, L, E, I2, c, rho, A, g = 500.0, 2.0, 70e9, 1.125e-7, 0.015, 2700.0, 1.5e-3, 9.81   # configs/modal/ex18/spar_static.bdf
w = rho * A * g
an = {2: dict(tip=P * L ** 3 / (3 * E * I2), slope=P * L ** 2 / (2 * E * I2), smax=P * L * c / I2),
      1: dict(tip=P * L ** 3 / (3 * E * I2) + w * L ** 4 / (8 * E * I2),
              slope=P * L ** 2 / (2 * E * I2) + w * L ** 3 / (6 * E * I2), smax=(P * L + w * L * L / 2) * c / I2)}
say("== Analytic beam theory (Euler-Bernoulli cantilever), NOT another code: configs/modal/ex18/spar_static.bdf")
say("   (10 CBAR, L 2 m, E 70e9 Pa, I2 1.125e-7 m^4, c 0.015 m, rho 2700, A 1.5e-3; SUBCASE 2 = 500 N tip load,")
say("   SUBCASE 1 = LOAD 10 = 500 N + GRAV 9.81 m/s^2 with PARAM COUPMASS 1). Lowest reference level (analytic).")
for sc in (2, 1):
    st, es = flaap(f"spar_ex18_sc{sc}")
    t = [r for r in st["displacements"] if r["grid"] == 11][0]
    b = [r for r in es["bars"] if r["element"] == 1][0]
    a_ = an[sc]
    say(f"  SUBCASE {sc}: tip deflection FLAAP {-t['t3']:.7g} m / beam theory {a_['tip']:.7g} m ({pct(-t['t3'], a_['tip']):+.4f} %); "
        f"tip slope {-t['r1']:.7g} / {a_['slope']:.7g} rad ({pct(-t['r1'], a_['slope']):+.4f} %); root fibre stress "
        f"{b['stress_max'] / 1e6:.6g} / {a_['smax'] / 1e6:.6g} MPa ({pct(b['stress_max'], a_['smax']):+.4f} %)")
    summary.append((f"ex18 spar SC {sc} (analytic)", "tip deflection / slope / root stress",
                    max(abs(pct(-t["t3"], a_["tip"])), abs(pct(-t["r1"], a_["slope"])),
                        abs(pct(b["stress_max"], a_["smax"]))) / 100, "beam theory"))
say("  The root stress of SUBCASE 1 is the end value of element 1 from its stiffness times the nodal displacements; the")
say("  gravity enters the FE model as nodal loads, beam theory as a continuous load (0.012 %, not analysed further).")
say("")

say("== Summary: largest relative difference per deck and quantity")
say(f"  {'deck':28s} {'quantity':58s} {'rel. diff':>10s}  source")
for d, q, v, s in summary:
    say(f"  {d:28s} {q:58s} {v:10.2e}  {s}")
say("")
say("Notes")
say(" - FLAAP bars table (code of 2026-12-23): moment_1a ... moment_2b follow the Nastran sign and are compared as printed;")
say("   per-end sa_max ... sb_min and sa1 ... sb4 (C D E F) are compared with SA-MAX ... SB-MIN, SA1 ... SB4 / SXC ... SXF.")
say(" - HA144C shells (code of 2026-12-23): Nx Ny Nxy, Mx My Mxy, Qx Qy and the fibre stresses are written in the MSC element axes")
say("   (x = bisector of the diagonals) with the MSC sign of M; they are compared as written.  Q of FLAAP is the element's own")
say("   consistent shear (S gamma), MSC's recovery is not documented, so only the cut sums above are an independent check.")
say(" - CoFE grids all have CD = 0, so the .f06 / .h5 displacements are in the basic axes as FLAAP's static.txt.")
with open(os.path.join(OUT, "comparison_static.txt"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("\n".join(lines_out) + "\n")

# ------------------------------------------------------------------ figure
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GREY, GREEN, BLUE, INK = "#8c8c8c", "#2e8b57", "#3b6fb6", "#222222"
fig, ax = plt.subplots(1, 3, figsize=(16, 5.2))
a = ax[0]
for k, v in fig_data.items():
    if "CROD" in k:
        b, r = v
        a.plot(r / 1e3, b / 1e3, "o", ms=6, mfc="none", mec=GREEN, mew=1.2)
for k, v in fig_data.items():
    if "CROD" not in k:
        smx, rmx, smn, rmn = v
        a.plot(rmx / 1e3, smx / 1e3, "s", ms=7, color=GREEN)
        a.plot(rmn / 1e3, smn / 1e3, "s", ms=7, color=GREEN)
lim = 220
a.plot([-lim, lim], [-lim, lim], "-", color=GREY, lw=1.0, zorder=0)
a.set_xlim(-lim, lim)
a.set_ylim(-lim, lim)
a.set_xlabel("MSC Nastran SOL 101")
a.set_ylabel("FLAAP")
a.set_title("(a) CoFE decks (deck units / 1000): rod axial stress (o),\nbar and beam extreme fibre stress (squares)", fontsize=10)
a.text(0.04, 0.96, "largest relative difference 3e-7\n(7 printed digits of FLAAP and Nastran)", transform=a.transAxes, va="top",
       fontsize=9, color=INK)
a.grid(color="#e5e7eb", lw=0.6)
a = ax[1]
span = np.array([grid_xyz[g][1] for g in grids])
for row, mk in ((range(0, 8), "LE"), (range(32, 40), "TE")):
    rr = list(row)
    a.plot(span[rr], REF[rr, 2], "o-", color=GREY, lw=2, ms=7, label="MSC Nastran (LE and TE grids)" if mk == "LE" else None)
    a.plot(span[rr], ha["ha144c_trimf"]["M"][rr, 2], "s--", color=GREEN, lw=1.5, ms=5,
           label="FLAAP" if mk == "LE" else None)
    a.plot(span[rr], ha["ha144c_trimf_interp"]["M"][rr, 2], ":", color=BLUE, lw=1.5,
           label="FLAAP, thickness interp (sensitivity)" if mk == "LE" else None)
a.set_xlabel("span y [in]")
a.set_ylabel("T3 [in]")
a.set_title(f"(b) HA144C plate, deflection of the LE and TE grids\ntip grid 40: FLAAP {pct(h['M'][-1, 2], REF[-1, 2]):+.1f} %, "
            f"interp {pct(ha['ha144c_trimf_interp']['M'][-1, 2], REF[-1, 2]):+.1f} %", fontsize=10)
a.legend(fontsize=9, frameon=False, loc="upper left")
a.grid(color="#e5e7eb", lw=0.6)
a = ax[2]
x = np.arange(1, 29)
a.bar(x - 0.2, h["vmr"] / 1e3, 0.4, color=GREY, label="MSC Nastran")
a.bar(x + 0.2, h["vmf"] / 1e3, 0.4, color=GREEN, label="FLAAP")
a.plot(x, ha["ha144c_trimf_interp"]["vmf"] / 1e3, "_", ms=9, mew=2, color=BLUE, ls="none",
       label="FLAAP, thickness interp (sensitivity)")
a.axvspan(0.5, 7.5, color="#f3f4f6", zorder=0)
a.axvspan(21.5, 28.5, color="#f3f4f6", zorder=0)
a.text(4, 76, "bevelled LE", ha="center", fontsize=8, color=INK)
a.text(25, 76, "bevelled TE", ha="center", fontsize=8, color=INK)
a.set_ylim(0, 105)
a.set_yticks(range(0, 81, 20))
a.set_xlabel("CQUAD4 element")
a.set_ylabel("von Mises at the centre [ksi]")
a.set_title(f"(c) HA144C plate, element von Mises stress\nelement 15: FLAAP {h['d_vm'][14]:+.1f} %, interior "
            f"{h['d_vm'][7:21].min():+.0f} to {h['d_vm'][7:21].max():+.0f} %", fontsize=10)
a.legend(fontsize=8.5, frameon=False, loc="upper center", ncol=1)
for s in ax:
    for sp in ("top", "right"):
        s.spines[sp].set_visible(False)
fig.suptitle("Structural static solution and element stresses: FLAAP vs MSC Nastran (other code)", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "comparison_static.png"), dpi=150)
print("wrote", os.path.join(OUT, "comparison_static.txt"), "and comparison_static.png")
