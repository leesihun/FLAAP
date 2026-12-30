"""Collect the CROP grid study: V_f(M) of mode 1 at the ZAERO density, matched Mach = crossing of V_f(M) = M a.
Usage: python -X utf8 summarize_convergence.py [out_file]   (reads CROP_CONV_DIR or output/convergence_runs)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
import crop_convergence as c
A = 340.27872
ZV92, ZM = 1027.123 * 0.3048, 0.9200         # crop.out: V at M 0.92 [m/s], matched Mach
MACHS = (0.90, 0.92, 0.95, 0.97, 0.98, 0.99)


def matched(r):
    m = np.array(sorted(r)); v = np.array([r[x][0] for x in m]); d = v - m * A
    for i in range(len(m) - 1):
        if d[i] > 0 >= d[i + 1]:
            return m[i] + (m[i + 1] - m[i]) * d[i] / (d[i] - d[i + 1]), True
    if d[-1] > 0:      # no crossing below the last Mach: extrapolate linearly from the last two (flag False)
        i = len(m) - 2
        return m[-1] + d[-1] / (d[i] - d[-1]) * (m[-1] - m[i]), False
    return m[0], False


def main():
    out = []
    names = sorted(n for n in os.listdir(c.OUT) if os.path.exists(os.path.join(c.OUT, n, "curves_machlist_pk.txt")))
    rowsl = []
    for n in names:
        r = c.rows(n)
        if not r:
            continue
        r = {m: v for m, v in r.items() if v[3] in ("ok", None) or "no matched" in str(v[3])}
        mm, inside = matched(r)
        if n.startswith("nb_"):
            mm, inside = float("nan"), False
        rowsl.append((n, r, mm, inside))
    out.append("% CROP grid study (zona6, wing nc x ns boxes, body na axial x nb circumferential panels, body_carry auto)")
    out.append("% V_f: lowest flutter speed [m/s] (mode 1 for the wing-body grids, mode 2 for nb_ = exposed wing alone) at the density of the ZAERO example (1.2245 kg/m3), PK, undamped; a = 340.27872 m/s")
    out.append("% M_match: Mach where V_f(M) = M a (linear interpolation; 'extrap' = no crossing inside the computed Mach list)")
    out.append("%% ZAERO crop.out: matched M 0.9200 (7.771 Hz); V at M 0.92 = %.2f m/s" % ZV92)
    out.append("table convergence")
    out.append("grid " + " ".join("Vf_%.2f" % m for m in MACHS) + " M_match M_match_vs_zaero_pct Vf092_vs_zaero_pct crossing")
    for n, r, mm, inside in rowsl:
        v = " ".join(("%.2f" % r[m][0]) if m in r else "-" for m in MACHS)
        v92 = r.get(0.92, (np.nan,))[0]
        if n.startswith("nb_"):
            out.append(f"{n} {v} - - - exposed_wing_only")
        else:
            out.append(f"{n} {v} {mm:.4f} {100*(mm/ZM-1):+.2f} {100*(v92/ZV92-1):+.2f} {'inside' if inside else 'extrap'}")
    out.append("end")
    # Richardson in 1/ns from the two finest strip counts (V = V_inf - c / ns)
    out.append("")
    out.append("% spanwise convergence V_f(ns) at nc = 20: V = V_inf - c / ns fitted to the two finest ns of each series")
    out.append("table spanwise_extrapolation")
    out.append("series mach ns_a Vf_a ns_b Vf_b V_inf V_inf_over_a")
    byname = {n: r for n, r, _, _ in rowsl}
    for label, pref, nss in (("wing+body (body 20x16)", "v_w20x%d_b20x16", (20, 30)), ("exposed wing alone, DLM", "nb_w20x%d", (20, 30))):
        for m in (0.92, 0.95, 0.97, 0.99):
            try:
                a, b = (byname[pref % n][m][0] for n in nss)
            except KeyError:
                continue
            na, nbb = nss
            c1 = (b - a) / (1 / na - 1 / nbb)
            vinf = b + c1 / nbb
            out.append(f"\"{label}\" {m} {na} {a:.2f} {nbb} {b:.2f} {vinf:.2f} {vinf / A:.4f}")
    out.append("end")
    txt = "\n".join(out) + "\n"
    print(txt)
    if len(sys.argv) > 1:
        open(sys.argv[1], "w", encoding="utf-8").write(txt)

if __name__ == "__main__":
    main()
