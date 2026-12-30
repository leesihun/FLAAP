"""Write the shipped BACT configs (config_bact_open_*.txt, config_bact_law3_*.txt) from one template.

Usage: python make_configs.py [rho_open.json]   rho_open.json = {tag: matched open-loop flutter density [kg/m^3]}
written by `bact_tunnel_scan.py` runs (default values below are the ones found with the current code).
"""
import json
import sys
from pathlib import Path

PSF = 47.88025898
HERE = Path(__file__).resolve().parent

# tag: (Mach, speed of sound [m/s], medium text)
CASES = {
    "M038_air": (0.38, 340.3, "air, a = 340.3 m/s (ISA sea level; assumption)"),
    "M050_air": (0.50, 340.3, "air, a = 340.3 m/s (ISA sea level; assumption)"),
    "M063_r12": (0.63, 155.2, "R-12, a = 155.2 m/s (ideal gas gamma 1.127, R 68.76 J/kg K, 311 K; assumption)"),
    "M077_r12": (0.77, 155.2, "R-12, a = 155.2 m/s (ideal gas gamma 1.127, R 68.76 J/kg K, 311 K; assumption)"),
    "M080_r12": (0.80, 155.2, "R-12, a = 155.2 m/s (ideal gas gamma 1.127, R 68.76 J/kg K, 311 K; assumption)"),
}

COMMON = """\
structure    modal_txt
structure_file bact_modes.txt
symmetry     symmetric
mach         {mach}
speed_of_sound {snd}
bref         0.2032
surface1     wing, 0, 0, 0, 0.4064, 0, 0.8128, 0, 0.4064, 12, 20
control1     te, wing, 0.75, 0.45, 0.75{gain}
control_mass 1.0
hinge_static_moment 0.012811
hinge_inertia 0.000827
nk           24
kmax         1.2
nlag         4
density      {rho:.5f}
damping      0.0012
actuator1    te, tf, num=27870.6, den=1, 185.136, 27324.1
sensor1      zle, acc, at=0.02062, 0.05, 0.0, dir=0,0,1, gain=0.101972
sensor2      zte, acc, at=0.33518, 0.05, 0.0, dir=0,0,1, gain=0.101972
"""

LAW3 = """\
% control law 3 of Mukhopadhyay (IFASD 1999, p.6): x1' = -10 x1 + 10 (zte - 0.4 zle), x2' = 5 x1 - 5 x2,
% dte = 50 x1 + x2 [deg, accelerations in g]; plus the digital implementation of p.10: 25 Hz anti-alias 157/(s+157) on
% the sensor difference, washout 5s/(s+5) and the 1/200 s delay (400-s)/(400+s) on the command; dte_cmd = -dte (Fig. 14
% "neg fb"); accelerometers positive up (Waszak p.9); the command of the actuator is in rad.
element1     diff, gain, k=1, -0.4, in=zte, zle, out=d
element2     aa, lowpass, f=24.9917, order=1, in=d, out=d_aa
element3     x1, tf, num=10, den=1, 10, in=d_aa, out=x1
element4     x2, tf, num=5, den=1, 5, in=x1, out=x2
element5     mix, gain, k=50, 1, in=x1, x2, out=u_deg
element6     wo, washout, f=0.79577, in=u_deg, out=u_wo
element7     dly, delay, t=0.005, order=1, in=u_wo, out=u_d
element8     fb, gain, k={sgn}0.0174533, in=u_d, out=te_cmd
"""


def head(tag, what):
    return (f"% BACT (NASA Benchmark Active Controls Technology) rigid NACA 0012 wing on the pitch-and-plunge apparatus, "
            f"{what}\n% Waszak AIAA 96-3437 Tables 1, 3, Fig. 1; Scott et al. (NTRS 20040105534) geometry; "
            f"medium: {CASES[tag][2]}\n")


def write(tag, rho_open, rho_cl, gain="", suffix="", sgn="-"):
    mach, snd, _ = CASES[tag]
    V0 = mach * snd
    g = f", {gain}" if gain else ""
    open_cfg = (head(tag, "open loop, matched flutter point (density from bact_tunnel_scan.py: V_f = Mach x a)")
                + f"model        ase\nmode         flutter_suppression\ntitle        BACT open loop flutter, M {mach}\n"
                + COMMON.format(mach=mach, snd=snd, rho=rho_open, gain=g)
                + f"velocities   {0.6 * V0:.1f}, {1.4 * V0:.1f}, 81\noutput_dir   ../output/open_{tag}{suffix}\n")
    (HERE / f"config_bact_open_{tag}{suffix}.txt").write_text(open_cfg, encoding="utf-8")
    law_cfg = (head(tag, "closed loop with control law 3 at the tunnel limit q = 200 psf (density = 2 q / V^2, V = Mach x a)")
               + f"model        ase\nmode         margins\ntitle        BACT closed loop law 3, M {mach}, q = 200 psf\n"
               + COMMON.format(mach=mach, snd=snd, rho=rho_cl, gain=g) + LAW3.format(sgn=sgn)
               + f"velocity     {V0:.2f}\nvelocities   {0.5 * V0:.1f}, {1.6 * V0:.1f}, 71\nloop_cut     te_cmd\n"
               + f"output_dir   ../output/law3_{tag}{suffix}\n")
    (HERE / f"config_bact_law3_{tag}{suffix}.txt").write_text(law_cfg, encoding="utf-8")


if __name__ == "__main__":
    rho = json.loads(Path(sys.argv[1]).read_text()) if len(sys.argv) > 1 else {}
    for tag, (mach, snd, _) in CASES.items():
        V0 = mach * snd
        rho200 = 2 * 200 * PSF / V0 ** 2
        write(tag, rho.get(tag, rho200 * 0.8), rho200)
    print("configs written")
