"""Copy the MSC Nastran numbers of example HA144C (SUBCASE 1, q = 2.0 psi) out of the MSC Nastran 2023.1 Aeroelastic
Analysis User's Guide into ha144c_plate/reference_ha144c.txt, unchanged, with their PDF page.  Also checks that the
FORCE cards of ha144c_plate/ha144c_static.bdf are the cards printed in Listing 7-13.

usage (repo root):  python -I -X utf8 validation/03_static_stress_fe_vs_nastran/input/extract_ha144c_reference.py
Needs pypdf.  Reads only; computes nothing but the text parse.
"""
import os
import re
import sys

import pypdf

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PDF = os.path.join(REPO, "validation", "gui_2026-12-10", "sources", "msc_aeroelastic_2023_1.pdf")
OUT = os.path.join(HERE, "ha144c_plate", "reference_ha144c.txt")
DECK = os.path.join(HERE, "ha144c_plate", "ha144c_static.bdf")
NUM = r"[-+]?\d*\.?\d+(?:E[-+]\d+)?"

r = pypdf.PdfReader(PDF)
page = {p: r.pages[p - 1].extract_text() for p in (286, 289, 290, 291, 292)}

# displacement vector, Listing 7-12, PDF p.289
disp = {}
for m in re.finditer(rf"^\s*(\d+)\s+G\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s*$", page[289], re.M):
    disp[int(m.group(1))] = m.groups()[1:]
assert sorted(disp) == list(range(1, 41)), sorted(disp)

# QUAD4 stresses, Listing 7-12, PDF p.290: two lines per element (fibre -t/2, +t/2)
lines = page[290].splitlines()
stress = []
for i, ln in enumerate(lines):
    m = re.match(rf"^0\s+(\d+)\s+((?:{NUM}\s+){{7}}{NUM})\s*$", ln)
    if m:
        a = m.group(2).split()
        b = lines[i + 1].split()
        assert len(b) == 8, b
        stress.append((int(m.group(1)), a, b))
assert [s[0] for s in stress] == list(range(1, 29))

# QUAD4 forces, Listing 7-12, PDF p.289 (elements 1-19) and p.290 (20-28): FX FY FXY MX MY MXY QX QY per element
qforce = {}
for p in (289, 290):
    sec = page[p].split("F O R C E S   I N   Q U A D R I L A T E R A L")[-1] if p == 289 else \
        page[p].split("S T R E S S E S   I N   Q U A D R I L A T E R A L")[0]
    for m in re.finditer(rf"^\s*(\d+)\s+((?:{NUM}\s+){{7}}{NUM})\s*$", sec, re.M):
        qforce[int(m.group(1))] = (p, m.group(2).split())
assert sorted(qforce) == list(range(1, 29)), sorted(qforce)

# monitor point coefficient of the applied (gravity) load, Listing 7-12, PDF p.286
cz = re.search(rf"BODY\s+CZ\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})\s+({NUM})", page[286]).groups()
q = re.search(rf"Q = ({NUM})", page[286]).group(1)
area = re.search(rf"AREA = ({NUM})", page[286]).group(1)

# FORCE cards of Listing 7-13 (PDF p.291-292) against the deck
def forces(text):
    out = {}
    for m in re.finditer(r"^FORCE\s+(\d+)\s+(\d+)\s+0\s+1\.0\s+0\.0\s+0\.0\s+(\S+)\s*$", text, re.M):
        out[(int(m.group(1)), int(m.group(2)))] = m.group(3)
    return out
printed = forces(page[291] + "\n" + page[292])
deck = {}
for ln in open(DECK, encoding="ascii"):
    if ln.startswith("FORCE,"):
        f = ln.strip().split(",")
        deck[(int(f[1]), int(f[2]))] = f[7]
assert printed == deck, sorted(set(printed.items()) ^ set(deck.items()))

with open(OUT, "w", encoding="utf-8", newline="\n") as fo:
    w = fo.write
    w("% MSC Nastran output of example HA144C (15-deg swept plate wing, 28 CQUAD4), SUBCASE 1 (TRIM 1, M 0.45, q 2.0 psi)\n")
    w("% Source: validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf (MSC Nastran 2023.1 Aeroelastic Analysis\n")
    w("%   User's Guide), Listing 7-12. PDF page = index in the PDF file (printed page = PDF page - 14).\n")
    w("% Copied by extract_ha144c_reference.py from the PDF text layer; values unchanged (lb, in, s, psi).\n")
    w("% The guide, PDF p.279: the third TRIMF load set applied in SOL 101 gives the same displacements and stresses.\n")
    w(f"% FORCE cards of the deck checked against Listing 7-13 (PDF p.291-292): {len(deck)} cards identical.\n")
    w("kind            reference_numbers\ncase            03\n")
    w("% q, area: PDF p.286 (printed p.272), AEROSTATIC DATA RECOVERY OUTPUT TABLES header\n")
    w(f"q_psi           {q}\narea_in2        {area}\n")
    w("% PDF p.286, STRUCTURAL MONITOR POINT TOTAL VEHICLE COEFFICIENTS, BODY CZ, column RIGID-APPLIED "
      "(the 1 g weight / (q S))\n")
    w(f"cz_rigid_applied  {cz[3]}\n\n")
    w("% PDF p.289 (printed p.275), DISPLACEMENT VECTOR, basic axes (all grids CD = 0), in and rad\n")
    w("table displacements records\n  grid  t1  t2  t3  r1  r2  r3\n")
    for g in sorted(disp):
        w(f"  {g}  " + "  ".join(disp[g]) + "\n")
    w("end\n\n")
    w("% PDF p.290 (printed p.276), STRESSES IN QUADRILATERAL ELEMENTS (QUAD4), element coordinate system, psi.\n")
    w("% fibre 1 = Z1 (-t/2), fibre 2 = Z2 (+t/2); angle in degrees\n")
    w("table quad4_stresses records\n  element  fibre  z  sx  sy  txy  angle  major  minor  von_mises\n")
    for e, a, b in stress:
        w(f"  {e}  1  " + "  ".join(a) + "\n")
        w(f"  {e}  2  " + "  ".join(b) + "\n")
    w("end\n\n")
    w("% PDF p.289-290 (printed p.275-276), FORCES IN QUADRILATERAL ELEMENTS (QUAD4), element coordinate system:\n")
    w("% membrane forces fx fy fxy [lbf/in], bending moments mx my mxy [lbf in/in], transverse shear forces qx qy [lbf/in]\n")
    w("table quad4_forces records\n  element  page  fx  fy  fxy  mx  my  mxy  qx  qy\n")
    for e in sorted(qforce):
        w(f"  {e}  {qforce[e][0]}  " + "  ".join(qforce[e][1]) + "\n")
    w("end\n")
print("wrote", OUT, len(disp), "grids,", len(stress), "elements,", len(qforce), "QUAD4 force rows,", len(deck),
      "FORCE cards checked")
