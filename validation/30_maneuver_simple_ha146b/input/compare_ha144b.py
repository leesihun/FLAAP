"""MSC Nastran HA144B (static aeroelastic roll of the BAH wing) against FLAAP: derivatives, trim roll rate, hinge moment,
box pressures, grid displacements, aileron effectiveness versus dynamic pressure and reversal.

Run the five configs first (from the repository root, outputs go to ../output/):
    for c in ha144b_derivatives ha144b_trim ha144b_effectiveness ha144b_effectiveness_noact; do
        python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_$c.txt; done
then:  python -X utf8 validation/30_maneuver_simple_ha146b/input/compare_ha144b.py   -> output/ha144b_compare.txt
FLAAP sign conventions: control + = trailing edge down; FLAAP Cl_aile = -Nastran CMX(AILE); roll_rate = -Nastran ROLL; z up = -basic z of the deck."""
import re
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result                 # noqa: E402

OUT = HERE.parent / "output"
PSI = 6894.757


def read_ref():
    scal, tabs, cur = {}, {}, None
    for ln in (HERE / "reference_msc_nastran_ha144b.txt").read_text().splitlines():
        if ln.startswith("table "):
            cur = ln.split()[1]; tabs[cur] = []
        elif ln.startswith("end"):
            cur = None
        elif ln.startswith("%") or not ln.strip():
            continue
        elif cur:
            if not ln.split()[0].isalpha() and not ln.split()[0].endswith("_psi") and ln.split()[0] != "idx":
                tabs[cur].append([float(x) for x in ln.split()])
        else:
            k, v = ln.split()[:2]
            scal[k] = float(v)
    return scal, {k: np.array(v) for k, v in tabs.items()}


def pct(a, b):
    return 100 * (a / b - 1)


def main():
    ref, tab = read_ref()
    L = ["% FLAAP vs MSC Nastran HA144B (static roll, BAH wing). difference = FLAAP / Nastran - 1"]
    # 1 derivatives
    sw = read_result(OUT / "ha144b_derivs" / "derivatives.txt")["derivatives"]
    d = {(r["variable"], r["coefficient"]): r for r in sw}
    L.append("[1] derivatives (rigid = unsplined / splined of Nastran, unrestrained = elastic, free-free)")
    for nm, key, rk in (("Cl_p rigid", ("roll_rate", "Cl"), "Cl_p_rigid"), ("Cl_p unrestrained", ("roll_rate", "Cl"), "Cl_p_unrestrained"),
                        ("Cl_aile rigid", ("aile", "Cl"), "Cl_aile_rigid"), ("Cl_aile unrestrained", ("aile", "Cl"), "Cl_aile_unrestrained")):
        v = d[key]["rigid" if "rigid" in nm else "unrestrained"]
        r = ref[rk]
        v = abs(v) if "aile" in nm else v
        L.append(f"    {nm:22s} FLAAP {v:+.7f}  Nastran {r:+.7f}  {pct(v, r):+.4f} %")
    L.append("    restrained Cl_p / Cl_aile / URDD4: FLAAP gives 'not available' (flaap/restrained.py rejects the GENEL model: wing grids carry only T3); Nastran -0.5189431 / 0.1054927 / -0.1064108: NOT compared")
    # 2 trim
    t = read_result(OUT / "ha144b_trim" / "results.txt")["summary"]
    pb = abs(t["pb_2V"])
    L.append("[2] trim (aileron 1.0 rad, q 4.0075 psi)")
    L.append(f"    pb/2V FLAAP {pb:.7f}  Nastran ROLL {ref['trim_roll_pb_2V']:.7f}  {pct(pb, ref['trim_roll_pb_2V']):+.4f} %")
    k_act = 5142661.12                              # CELAS2 of the aileron actuator [lb-in/rad]
    mh_n = k_act * abs(ref["rot_R2_grid12"]) * 0.1129848290  # N m
    mh = abs(t["hinge_moments_Nm"]["aile"])
    L.append(f"    aileron hinge moment FLAAP {mh:.1f} N m; Nastran actuator spring k R2 = {k_act:.2f} x {abs(ref['rot_R2_grid12']):.6f} = {mh_n:.1f} N m ({pct(mh, mh_n):+.2f} %; the spring moment equals the hinge moment up to the actuator mass inertia, which is zero in a static solution)")
    # 3 boxes
    cp = read_result(OUT / "ha144b_trim" / "cp.txt")
    cpv = np.asarray(cp["re"])[0, 0]
    nb = tab["boxes"]
    cn = nb[:, 2]
    rel = (cpv - cn) / np.maximum(np.abs(cn), 1e-12)
    L.append(f"[3] 58 box pressure coefficients dCp: relative difference RMS {100 * np.sqrt(np.mean(rel ** 2)):.4f} %, max {100 * np.max(np.abs(rel)):.4f} % (box 6: FLAAP {cpv[5]:+.5f}, Nastran {cn[5]:+.5f})")
    # 4 displacements
    r = read_result(OUT / "ha144b_trim" / "modes.txt")
    sh, rot, sc = np.asarray(r["shapes"]), np.asarray(r["rotations"]), np.asarray(r["shape_scale"])
    txt = (OUT / "ha144b_trim" / "results.txt").read_text(encoding="utf8")
    eta = np.array([float(re.search(r"summary\.trim_state\." + re.escape(k) + r"\s+(\S+)", txt).group(1)) for k in ["roll"] + [f'"mode {i}"' for i in range(2, 13)]])
    uz = (sh[:, :, 2] * (eta * sc)[:, None]).sum(0) / 0.0254
    ry = (rot[:, :, 1] * (eta * sc)[:, None]).sum(0)
    ids = list(r["node_ids"])
    grids = {7: 368., 8: 368., 9: 458., 10: 458., 12: 368.}
    F = np.array([-uz[ids.index(g)] for g in grids]); N = np.array([ref[f"disp_T3_grid{g}"] for g in grids]); Y = np.array(list(grids.values()))
    phi0 = np.sum((N - F) * Y) / np.sum(Y * Y)
    L.append(f"[4] grid T3 displacements [in]: Nastran values are relative to the SUPORT (GRID 11 does not rotate); FLAAP's trim state is mean-axis, so one rigid roll offset about GRID 11 is fitted on the 5 values (phi0 = {phi0:+.6f} rad, a fitted frame offset, not a tuning of the compared elastic shape):")
    for g, f, n_ in zip(grids, F, N):
        L.append(f"    GRID {g:2d}: FLAAP {f + phi0 * grids[g]:+.5f}  Nastran {n_:+.5f}  {pct(f + phi0 * grids[g], n_):+.4f} %   (before the offset {pct(f, n_):+.2f} %)")
    L.append(f"    aileron rotation R2 of GRID 12: FLAAP {abs(ry[ids.index(12)]):.7f} rad  Nastran {abs(ref['rot_R2_grid12']):.7f} rad  {pct(abs(ry[ids.index(12)]), abs(ref['rot_R2_grid12'])):+.4f} %")
    # 5 effectiveness vs q
    fig = tab["figure7_9"]
    for run, desc in (("ha144b_effectiveness_noact", "without the aileron actuator mode (the basis of Figure 7-9)"), ("ha144b_effectiveness", "with the actuator mode (basis of the 0.203284 of the listing)")):
        s = read_result(OUT / run / "derivatives.txt")["sweep"]
        V = sorted({x["velocity"] for x in s})
        g = lambda v, var: [x["unrestrained"] for x in s if x["velocity"] == v and x["variable"] == var and x["coefficient"] == "Cl"][0]    # noqa: E731
        q = np.array([[x["q"] for x in s if x["velocity"] == v][0] for v in V]) / PSI
        cla = np.array([g(v, "aile") for v in V]); clp = np.array([g(v, "roll_rate") for v in V])
        eff = cla / clp
        rigid_f = d[("aile", "Cl")]["rigid"] / d[("roll_rate", "Cl")]["rigid"]       # q = 0 value (rigid)
        L.append(f"[5] aileron effectiveness pb/2V = -Cl_a/Cl_p versus q, FLAAP {desc}")
        L.append(f"    q [psi]   figure 7-9 (+-0.001)   FLAAP    difference [pb/2V]")
        for qq, fv in (fig if "noact" in run else []):
            e = np.interp(qq, np.r_[0.0, q], np.r_[rigid_f, eff])
            sign = 1.0
            L.append(f"    {qq:6.2f}   {fv:8.4f}            {sign * e:8.4f}  {e - fv:+8.4f} ({pct(e, fv):+.1f} %)")
        i = np.where(np.diff(np.sign(cla)) != 0)[0][0]
        q0 = q[i] - cla[i] * (q[i + 1] - q[i]) / (cla[i + 1] - cla[i])
        v0 = np.interp(q0, q, V)
        L.append(f"    reversal: FLAAP q = {q0:.3f} psi, V = {v0 / 0.44704:.1f} mph; Nastran text {ref['reversal_q_psi']:.2f} psi, {ref['reversal_V_mph']:.0f} mph  ({pct(q0, ref['reversal_q_psi']):+.2f} %, {pct(v0 / 0.44704, ref['reversal_V_mph']):+.2f} %)")
        L.append(f"    pb/2V at q = 4.0075 psi: FLAAP {np.interp(4.0075, q, eff):.5f}; Nastran listing {ref['trim_roll_pb_2V']:.6f} (with actuator), figure 7-9 at 4.04 psi 0.2156")
    (OUT / "ha144b_compare.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
