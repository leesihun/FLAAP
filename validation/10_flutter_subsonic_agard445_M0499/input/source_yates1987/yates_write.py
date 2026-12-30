"""Write Yates (1987) NASA TM-100492 Table 2 + Table 4 (weakened model 3, modes 1-4) as a FLAAP modal_txt file."""
import json, sys, numpy as np
r = json.load(open('yates_parsed.json'))
OUT, CSV = sys.argv[1], sys.argv[2]
J = {int(k): v for k, v in r['joints_in'].items()}
fixes = []
J[19] = [18.0361, 3.0, 0.0]; fixes.append("Table 2 joint 19: OCR '.180361_-02 .300000F_-01' read as x 18.0361, y 3.0 (row y = 3 in)")
M = {}
for m in range(1, 5):
    M[m] = {int(k): v for k, v in r['mode%d' % m].items()}
    for j in range(3, 10):
        M[m][j] = [0.0] * 5
fixes.append("joints 3-9 (clamped root) printed '0. *' in every mode: set to 0")
M[2][1] = [.204E-05, .811E-05, -.315E+00, .213E-01, -.106E+00]
M[2][2] = [.227E-05, .555E-05, -.128E+00, .250E-01, -.983E-01]
fixes.append("mode 2 joints 1-2: joint numbers lost by OCR, rows taken in table order")
M[1][16][0] = 0.0
fixes.append("mode 1 joint 16 x-deflection unreadable ('._83E-10', order 1e-10 in): set to 0")
for m in M:
    assert sorted(M[m]) == list(range(1, 122)), m
    for j in M[m]:
        assert len(M[m][j]) == 5 and all(x is not None for x in M[m][j]), (m, j, M[m][j])
F = [9.5992, 38.1650, 48.3482, 91.5448]
L = ["1st bending", "1st torsion", "2nd bending", "2nd torsion"]
o = []
w = o.append
w("% AGARD 445.6 weakened model 3 (2.5-ft semispan wall-mounted wing), finite-element modes")
w("% Source: E. C. Yates Jr., 'AGARD Standard Aeroelastic Configurations for Dynamic Response I - Wing 445.6',")
w("%         NASA TM-100492 (1987): Table 2 (joint locations, in) and Table 4 (modes 1-4, deflections).")
w("% Units of the report: inch, lbf, s.  Modes normalised to unit generalized mass (lb-sec^2/in), report p.3.")
w("% Only the translations are copied (x, y, z deflections).  The report's slope columns are not used:")
w("% the surface spline needs only the normal deflection.")
w("% Transcribed from the scanned report by OCR; fixes: " + "; ".join(fixes))
w("kind            modes")
w("title           Mode shapes and frequencies")
w("name            AGARD 445.6 weakened 3 (Yates 1987 Table 4)")
w("units           in_lbf_s")
w("n_modes         4")
w("n_nodes         121")
w("")
w("table modes")
w("  mode  label  freq_hz  omega_rad_s  gen_mass")
for i in range(4):
    w('  %d  "%s"  %.4f  %.6f  1' % (i + 1, L[i], F[i], 2 * np.pi * F[i]))
w("end")
w("")
w("% joint locations [in] (Table 2)")
w("table nodes")
w("  node  x  y  z  id")
for j in range(1, 122):
    x, y, z = J[j]
    w("  %d  %.6g  %.6g  %.6g  %d" % (j, x, y, z, j))
w("end")
w("")
w("% display mesh: 11 x 11 joints, 3-in spanwise rows")
w("table quads")
w("  n1  n2  n3  n4")
for i in range(10):
    for k in range(10):
        a = i * 11 + k + 1
        w("  %d  %d  %d  %d" % (a, a + 1, a + 12, a + 11))
w("end")
for m in range(1, 5):
    w("")
    w("%% mode %d, f = %.4f Hz (Table 4(%s))" % (m, F[m - 1], "abcd"[m - 1]))
    w("table shape.%d" % m)
    w("  node  ux  uy  uz")
    for j in range(1, 122):
        v = M[m][j]
        w("  %d  %.3E  %.3E  %.3E" % (j, v[0], v[1], v[2]))
    w("end")
open(OUT, 'w', encoding='utf-8').write("\n".join(o) + "\n")
with open(CSV, 'w', encoding='utf-8') as f:
    f.write("# Yates 1987 NASA TM-100492 Table 4, weakened model 3. Columns as printed: x y z dz/dx dz/dy (in)\n")
    f.write("mode,joint,x_in,y_in,dx,dy,dz,col_dzdx,col_dzdy\n")
    for m in range(1, 5):
        for j in range(1, 122):
            f.write("%d,%d,%g,%g,%s\n" % (m, j, J[j][0], J[j][1], ",".join("%.3E" % x for x in M[m][j])))
print("ok")
