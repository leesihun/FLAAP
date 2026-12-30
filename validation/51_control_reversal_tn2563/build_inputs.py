"""Write the FLAAP inputs of case 51 (decks and configs) from tn2563.py (geometry, digitised stiffness,
calibration.json).  Run: python validation/51_control_reversal_tn2563/build_inputs.py [--recalibrate]"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tn2563 as T

HERE = Path(__file__).resolve().parent
INP = HERE / "input"
RHO = 1.225            # kg/m^3 (sea level; the tunnel density is not stated in the report)


def v_of_q(q_psf, rho=RHO):
    return (2.0 * q_psf * T.PSF / rho) ** 0.5


def surface_lines(wing, split_full=False):
    cr, ct = T.CROOT * T.IN, T.CTIP * T.IN
    xr, xt = float(T.x_le(0.0, wing)) * T.IN, float(T.x_le(1.0, wing)) * T.IN
    b2 = T.SEMISPAN_M
    if not split_full:
        return [f"surface1     wing, {xr:.7f}, 0.0, 0.0, {cr:.7f}, {xt:.7f}, {b2:.7f}, 0.0, {ct:.7f}, 10, 40"]
    return [f"surface1     wing_r, {xr:.7f}, 0.0, 0.0, {cr:.7f}, {xt:.7f}, {b2:.7f}, 0.0, {ct:.7f}, 10, 40",
            f"surface2     wing_l, {xt:.7f}, {-b2:.7f}, 0.0, {ct:.7f}, {xr:.7f}, 0.0, 0.0, {cr:.7f}, 10, 40"]


def control_lines(ail, full=False):
    a, b = T.AILERONS[ail]
    if not full:
        return [f"control1     aileron, wing, 0.7, {a:.4f}, {b:.4f}"]
    return [f"control1     aileron, wing_r, 0.7, {a:.4f}, {b:.4f}",
            f"control2     aileron, wing_l, 0.7, {1 - b:.4f}, {1 - a:.4f}, 1.0, antisym"]


def header(title, notes):
    return "".join(f"% {n}\n" for n in notes) + f"title        {title}\n"


def write_all(recal=False):
    cal_path = INP / "calibration.json"
    if recal or not cal_path.exists():
        cal = {}
        for w in ("straight", "swept"):
            cei, cgj = T.calibrate(w)
            cal[w] = {"scale_EI": cei, "scale_GJ": cgj}
        cal_path.write_text(json.dumps(cal, indent=1))
    cal = json.loads(cal_path.read_text())
    for w in ("straight", "swept"):
        for tag, kw in (("", dict(clamp=True, full=False)), ("_full", dict(clamp=True, full=True)),
                        ("_free", dict(clamp=False, full=True))):
            text, _ = T.write_deck(None, w, cal[w]["scale_EI"], cal[w]["scale_GJ"], **kw)
            body = ("SPC = 1\n" if kw["clamp"] else "") + "BEGIN BULK\n" + text + "ENDDATA\n"
            (INP / f"spar_{w}{tag}.bdf").write_text(body)
    qmax = 110.0
    for w, ails in (("straight", T.STRAIGHT_AILERONS), ("swept", T.SWEPT_AILERONS)):
        for ail in ails:
            name = f"config_control_{w}_{ail}.txt"
            cfg = [
                f"% FLAAP config - NACA TN 2563 {w} wing, {ail} span 0.3c aileron: control effectiveness and reversal",
                "% (restrained half wing, antisymmetric aero = aileron roll). Spar EI, GJ: digitised design curves (Fig. 10)",
                "% times one constant each so that Table II static deflection / twist are reproduced (calibration.json).",
                "model        trim", "mode         control",
                f"title        TN 2563 {w} wing, {ail} aileron - control effectiveness and reversal",
                "structure    nastran", f"structure_file  spar_{w}.bdf", "units        si", "symmetry     antisymmetric",
                "nmodes       16", *surface_lines(w), *control_lines(ail),
                "control      aileron", "effectiveness_output roll", "amplitude_deg 1.0", "mach         0.0",
                f"density      {RHO}", f"velocities   2, {v_of_q(qmax):.2f}, 111", f"velocity     {v_of_q(30.0):.4f}",
                f"output_dir   ../output/control_{w}_{ail}"]
            (INP / name).write_text("\n".join(cfg) + "\n")
    for w, ails in (("straight", T.STRAIGHT_AILERONS), ("swept", T.SWEPT_AILERONS)):
        for ail in ails:
            cfg = [f"% FLAAP config - NACA TN 2563 {w} wing, {ail} span aileron: roll damping Cl_p, aileron derivative Cl_delta",
                   "% (rigid / flexible restrained) versus speed on the free-free full-span spar model; the steady",
                   "% helix angle pb/2V per degree of aileron is -Cl_delta / Cl_p (zero rolling moment).",
                   "model        trim", "mode         derivatives",
                   f"title        TN 2563 {w} wing, {ail} aileron - roll derivatives versus speed",
                   "structure    nastran", f"structure_file  spar_{w}_free.bdf", "units        si", "symmetry     none",
                   "spline_scope surface", "nmodes       24", "rigid_modes  true", "rigid_body_axes roll",
                   *surface_lines(w, True), *control_lines(ail, True), "mach         0.0", f"density      {RHO}",
                   f"velocity     {v_of_q(30.0):.4f}", f"velocities   2, {v_of_q(60.0):.2f}, 13",
                   f"output_dir   ../output/derivatives_{w}_{ail}"]
            (INP / f"config_derivatives_{w}_{ail}.txt").write_text("\n".join(cfg) + "\n")
    # full-span check of the antisymmetric half model
    cfg = ["% FLAAP config - TN 2563 straight wing, 0.4 span aileron, FULL span restrained model (check of the antisymmetric half model)",
           "model        trim", "mode         control", "title        TN 2563 straight wing 0.4 aileron, full span",
           "structure    nastran", "structure_file  spar_straight_full.bdf", "units        si", "symmetry     none",
           "spline_scope surface",
           "nmodes       24", *surface_lines("straight", True), *control_lines("0.4", True), "control      aileron",
           "effectiveness_output roll", "amplitude_deg 1.0", "mach         0.0", f"density      {RHO}",
           f"velocities   2, {v_of_q(60.0):.2f}, 59", f"velocity     {v_of_q(30.0):.4f}",
           "output_dir   ../output/control_straight_0.4_fullspan"]
    (INP / "config_control_straight_0.4_fullspan.txt").write_text("\n".join(cfg) + "\n")


if __name__ == "__main__":
    write_all("--recalibrate" in sys.argv)
    print("written", len(list(INP.glob('config_*.txt'))), "configs")
