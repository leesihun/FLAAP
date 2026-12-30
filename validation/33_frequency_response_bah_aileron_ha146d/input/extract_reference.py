"""Reads the printed table "COMPLEX FORCES OF SINGLE POINT CONSTRAINT (MAGNITUDE/PHASE)" of HA146D (Listing 9-12,
MSC Nastran 2023.1 Aeroelastic Analysis User's Guide, PDF pp.720-721) from the PDF text layer and writes
reference_msc_nastran_ha146d.txt.  Usage: python -X utf8 extract_reference.py <guide.pdf> <out.txt>"""
import re
import sys

from pypdf import PdfReader

pdf, outp = sys.argv[1], sys.argv[2]
r = PdfReader(pdf)
lines = []
for pg in (720, 721):                                    # PDF page numbers (1-based)
    lines += (r.pages[pg - 1].extract_text(extraction_mode="layout") or "").splitlines()
num = r"[-+]?\d+\.?\d*(?:E[-+]?\d+)?"
rows = {}
i = 0
while i < len(lines):
    m = re.match(rf"\s*({num})\s+G\s+(.*)$", lines[i])
    if m:
        mag = [float(x) for x in re.findall(num, m.group(2))]
        j = i + 1
        while not re.search(num, lines[j]):
            j += 1
        ph = [float(x) for x in re.findall(num, lines[j])]
        if len(mag) == 6 and len(ph) == 6:
            rows[round(float(m.group(1)), 6)] = (mag, ph)
        i = j
    i += 1
f = sorted(rows)
assert len(f) == 51 and abs(f[0]) < 1e-12 and abs(f[-1] - 5.0) < 1e-9, (len(f), f[:3], f[-3:])
with open(outp, "w", encoding="utf-8") as o:
    o.write("""% Reference numbers of case 33 (MSC Nastran HA146D), copied by extract_reference.py from the text layer of
%   validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf, Listing 9-12 "Output for Frequency Response to Oscillating Aileron",
%   PDF pp.720-721 (guide pp.706-707): "COMPLEX FORCES OF SINGLE POINT CONSTRAINT (MAGNITUDE/PHASE)", POINT-ID = 11, 51 lines 0 .. 5 Hz.
%   T3 = shear, R2 = torque, R3 = root bending moment (Figures 9-10 / 9-11 plot R3 and R2). Units lb-in-s: force lbf, moment lbf in.
%   Phase in degrees 0 .. 360. Nastran prints T1 T2 R1 as 0.0 (constrained / not loaded).
%   The restart run HA146DR (Listing 9-15, PDF p.726 ff.) prints the same table; its 0 Hz line differs in the 4th digit
%   (T3 2.885140E+05 against 2.885785E+05 here) and 0.1 Hz agrees to 6 digits.
kind reference
source "msc_aeroelastic_2023_1.pdf Listing 9-12 PDF pp.720-721"
units "lbf, lbf in, deg"

table spcf_grid11
   f_hz  T3_abs  T3_phase_deg  R2_abs  R2_phase_deg  R3_abs  R3_phase_deg
""")
    for x in f:
        mag, ph = rows[x]
        o.write(f"   {x:.4f}  {mag[2]:.6e}  {ph[2]:.4f}  {mag[4]:.6e}  {ph[4]:.4f}  {mag[5]:.6e}  {ph[5]:.4f}\n")
    o.write("end\n")
print("wrote", outp, len(f), "lines")
