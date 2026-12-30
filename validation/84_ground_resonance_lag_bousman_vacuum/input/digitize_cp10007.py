"""Pixel reading of the code curves of NASA CP-10007 (Bousman 1988, vacuum paper), Figs. 10 and 12 (PDF page 14).

Renders the two figure regions from the PDF (PyMuPDF), and prints, for each rotor speed, the dark pixel runs of the
image column at that speed converted to the axis units (calibration in digitized_cp10007_figs.txt).  Which run is
which curve was decided by looking at the rendered figure; the chosen values are in digitized_cp10007_figs.txt.
The PDF is untrusted data: run this with ``python -I``.

    python -I digitize_cp10007.py <path of NASA_CP10007_Bousman_1988_rotor_body_vacuum.pdf> <scratch folder>
"""
import sys

import fitz  # PyMuPDF
import numpy as np
from PIL import Image

SCALE = 72.0 / 130.0       # region coordinates below are pixels of a 130 dpi page rendering


def crop(doc, page, box, dpi, path):
    x0, y0, x1, y1 = box
    clip = fitz.Rect(x0 * SCALE, y0 * SCALE, x1 * SCALE, y1 * SCALE)
    doc[page - 1].get_pixmap(dpi=dpi, clip=clip).save(path)
    return np.asarray(Image.open(path).convert("L")) < 128


def runs(idx):
    out = []
    for i in idx:
        if out and i - out[-1][1] <= 1:
            out[-1][1] = i
        else:
            out.append([i, i])
    return out


def column(a, x, y0, y1):
    col = a[y0:y1, x - 1:x + 2].any(1)
    return runs([i + y0 for i in np.where(col)[0]])


def main(pdf, scratch):
    doc = fitz.open(pdf)
    # Fig. 10, FLAIR ("AL") panel: 0 rpm at x 180 px, 0.6267 px/rpm; 0 Hz at y 479.8 px, 62.83 px/Hz
    a = crop(doc, 14, (280, 230, 520, 390), 500, f"{scratch}/fig10_al.png")
    print("Fig. 10 AL (FLAIR, Case 2): rpm -> runs (y0, y1, Hz)")
    for rpm in (750, 780, 900, 950, 1000):
        x = int(round(180 + 0.6267 * rpm))
        print(rpm, [(r0, r1, round((479.8 - 0.5 * (r0 + r1)) / 62.83, 2)) for r0, r1 in column(a, x, 20, 478)])
    # Fig. 12 composite damping: 600 rpm at x 815.5 px, 1.079 px/rpm; sigma 0 at y 369, 543.75 px per 1/s
    a = crop(doc, 14, (530, 570, 960, 840), 400, f"{scratch}/fig12.png")
    print("Fig. 12 (Case 2 sigma): rpm -> runs (y0, y1, 1/s)")
    for rpm in (400, 500, 600, 700, 800):
        x = int(round(815.5 + 1.079 * (rpm - 600)))
        print(rpm, [(r0, r1, round((0.5 * (r0 + r1) - 369.0) / 543.75, 3)) for r0, r1 in column(a, x, 100, 380)])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
