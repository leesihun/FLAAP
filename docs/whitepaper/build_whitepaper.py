"""Build the FLAAP technical whitepaper (Korean) as a PDF.

    python tools/run_all_configs.py          # (re)generate output/* used for figures
    python -X utf8 validation/report.py      # validation/REPORT.md from the case folders (chapter 4)
    python docs/whitepaper/build_whitepaper.py

Output: docs/FLAAP_Whitepaper.pdf.  Figures are regenerated from the run outputs
into docs/whitepaper/figures, equations are rendered with matplotlib mathtext.
"""
from __future__ import annotations

import re
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
EQD = HERE / "eq"
OUT = ROOT / "output"
from flaap.io.results_txt import read_result  # noqa: E402
VAL = ROOT / "validation"


def vfile(name):
    """A validation log / figure: validation/<case>/output/<name> (one folder per test case)."""
    hits = sorted(VAL.glob(f"*/output/{name}"))
    return hits[0] if hits else VAL / name
PDF = ROOT / "docs" / "FLAAP_Whitepaper.pdf"
FIG.mkdir(exist_ok=True)
EQD.mkdir(exist_ok=True)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
from matplotlib import mathtext  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402

from reportlab.lib import colors  # noqa: E402
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY  # noqa: E402
from reportlab.lib.pagesizes import A4  # noqa: E402
from reportlab.lib.styles import ParagraphStyle  # noqa: E402
from reportlab.lib.units import mm  # noqa: E402
from reportlab.pdfbase import pdfmetrics  # noqa: E402
from reportlab.pdfbase.ttfonts import TTFont  # noqa: E402
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Frame, Image, KeepTogether,  # noqa: E402
                                NextPageTemplate, PageBreak, PageTemplate, Preformatted,
                                Spacer, Table, TableStyle)
from reportlab.platypus import Paragraph as _Paragraph  # noqa: E402
from reportlab.platypus.tableofcontents import TableOfContents  # noqa: E402

# --------------------------------------------------------------------------- style
INK = "#17211e"
GREEN = "#126b57"
AMBER = "#b76b2a"
RED = "#b84d48"
BLUE = "#3f6f91"
GREY = "#6b7570"
PAPER = "#f3f1eb"
PANEL = "#fbfaf6"
ACID = "#ccf48d"
SERIES = [GREEN, AMBER, BLUE, RED, "#7a5c99", "#4b8b3b", "#a0526d", "#3a3a3a"]

plt.rcParams.update({
    "font.family": ["Malgun Gothic", "DejaVu Sans"], "axes.unicode_minus": False, "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "axes.edgecolor": "#55605b", "axes.linewidth": 0.7, "axes.grid": True, "grid.color": "#d9d6cc",
    "grid.linewidth": 0.6, "axes.prop_cycle": matplotlib.cycler(color=SERIES), "legend.fontsize": 8,
    "legend.frameon": False, "figure.dpi": 100, "savefig.dpi": 200, "mathtext.fontset": "cm",
    "axes.spines.top": False, "axes.spines.right": False,
})

FONT_DIR = Path(r"C:\Windows\Fonts")
pdfmetrics.registerFont(TTFont("Malgun", str(FONT_DIR / "malgun.ttf")))
pdfmetrics.registerFont(TTFont("MalgunBd", str(FONT_DIR / "malgunbd.ttf")))
pdfmetrics.registerFont(TTFont("Consolas", str(FONT_DIR / "consola.ttf")))
pdfmetrics.registerFont(TTFont("SegoeUI", str(FONT_DIR / "segoeui.ttf")))
pdfmetrics.registerFont(TTFont("SegoeUIBd", str(FONT_DIR / "segoeuib.ttf")))
pdfmetrics.registerFont(TTFont("SymbolUI", str(FONT_DIR / "seguisym.ttf")))
from reportlab.pdfbase.pdfmetrics import registerFontFamily  # noqa: E402

registerFontFamily("Malgun", normal="Malgun", bold="MalgunBd", italic="Malgun", boldItalic="MalgunBd")
registerFontFamily("SegoeUI", normal="SegoeUI", bold="SegoeUIBd", italic="SegoeUI", boldItalic="SegoeUIBd")
registerFontFamily("SymbolUI", normal="SymbolUI", bold="SymbolUI", italic="SymbolUI", boldItalic="SymbolUI")
_FALLBACK = []          # (font, pattern) for the characters that Malgun does not have; an accent takes its letter along
_have = set(pdfmetrics.getFont("Malgun").face.charToGlyph)
for _font, _accents in (("SegoeUI", r"[^\s<>&;][\u0300-\u036f]|"), ("SymbolUI", "")):
    _glyphs = set(pdfmetrics.getFont(_font).face.charToGlyph)
    _new = "".join(re.escape(chr(c)) for c in sorted(_glyphs - _have) if 0x80 <= c < 0x2c00)
    _FALLBACK.append((_font, re.compile(f"(?:{_accents}[{_new}])+")))
    _have |= _glyphs


class Paragraph(_Paragraph):
    """Paragraph whose characters missing in Malgun come from another font, with subscripts that stay on the line."""

    def __init__(self, text, *args, **kw):
        if isinstance(text, str):
            for font, pattern in _FALLBACK:
                text = pattern.sub(lambda m: f'<font name="{font}">{m[0]}</font>', text)
            text = text.replace("<sub>", '<sub rise="2" size="6.6">')
        super().__init__(text, *args, **kw)


PAGE_W, PAGE_H = A4
MARGIN = 20 * mm
TEXT_W = PAGE_W - 2 * MARGIN

S = {
    "body": ParagraphStyle("body", fontName="Malgun", fontSize=9.6, leading=15.2, alignment=TA_JUSTIFY,
                           textColor=colors.HexColor(INK), spaceAfter=5),
    "small": ParagraphStyle("small", fontName="Malgun", fontSize=8.2, leading=11.5,
                            textColor=colors.HexColor(GREY)),
    "caption": ParagraphStyle("caption", fontName="Malgun", fontSize=8.2, leading=11.5, alignment=TA_CENTER,
                              textColor=colors.HexColor(GREY), spaceBefore=3, spaceAfter=10),
    "h1": ParagraphStyle("h1", fontName="MalgunBd", fontSize=17, leading=23, textColor=colors.HexColor(GREEN),
                         spaceBefore=6, spaceAfter=10),
    "h2": ParagraphStyle("h2", fontName="MalgunBd", fontSize=12.5, leading=17, textColor=colors.HexColor(INK),
                         spaceBefore=12, spaceAfter=6),
    "h3": ParagraphStyle("h3", fontName="MalgunBd", fontSize=10.5, leading=14, textColor=colors.HexColor(GREEN),
                         spaceBefore=8, spaceAfter=4),
    "bullet": ParagraphStyle("bullet", fontName="Malgun", fontSize=9.6, leading=14.6, leftIndent=12,
                             bulletIndent=2, textColor=colors.HexColor(INK), spaceAfter=2),
    "code": ParagraphStyle("code", fontName="Consolas", fontSize=7.9, leading=10.4, textColor=colors.HexColor(INK),
                           backColor=colors.HexColor(PANEL), borderColor=colors.HexColor("#d9d6cc"),
                           borderWidth=0.6, borderPadding=6, leftIndent=6, rightIndent=6, spaceBefore=4,
                           spaceAfter=10),
    "cell": ParagraphStyle("cell", fontName="Malgun", fontSize=8, leading=10.6, textColor=colors.HexColor(INK)),
    "cellb": ParagraphStyle("cellb", fontName="MalgunBd", fontSize=8, leading=10.6, textColor=colors.white),
    "toc1": ParagraphStyle("toc1", fontName="MalgunBd", fontSize=10.5, leading=17, leftIndent=0),
    "toc2": ParagraphStyle("toc2", fontName="Malgun", fontSize=9.2, leading=14, leftIndent=16),
    "box": ParagraphStyle("box", fontName="Malgun", fontSize=9.2, leading=14, textColor=colors.HexColor(INK),
                          backColor=colors.HexColor("#e9f3ec"), borderColor=colors.HexColor(GREEN),
                          borderWidth=0.8, borderPadding=8, spaceBefore=6, spaceAfter=12),
}

# --------------------------------------------------------------------------- helpers
_eq_no = [0]
_fig_no = [0]
_tab_no = [0]


def P(text, style="body"):
    return Paragraph(text, S[style])


def bullets(items):
    return [Paragraph(t, S["bullet"], bulletText="•") for t in items]


def code(text):
    return Preformatted(text.strip("\n"), S["code"])


def eq(tex, size=11.5, number=True):
    """Display equation rendered by mathtext, centred, with an equation number."""
    _eq_no[0] += 1
    name = EQD / f"eq{_eq_no[0]:03d}.png"
    mathtext.math_to_image(f"${tex}$", str(name), dpi=300, prop=FontProperties(size=size), format="png")
    from PIL import Image as PILImage
    w, h = PILImage.open(name).size
    fit = min(1.0, (TEXT_W - 38 * mm) / (w * 72 / 300))     # a long equation must not run into its number
    img = Image(str(name), width=fit * w * 72 / 300, height=fit * h * 72 / 300)
    num = Paragraph(f"({_eq_no[0]})" if number else "", S["small"])
    t = Table([["", img, num]], colWidths=[18 * mm, TEXT_W - 36 * mm, 18 * mm])
    t.setStyle(TableStyle([("ALIGN", (1, 0), (1, 0), "CENTER"), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                           ("ALIGN", (2, 0), (2, 0), "RIGHT"), ("TOPPADDING", (0, 0), (-1, -1), 3),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
    return t


def figure(path, caption, width=None, max_h=105 * mm):
    path = Path(path)
    if not path.exists():
        return [P(f"<i>(그림 없음: {path.name})</i>", "small")]
    _fig_no[0] += 1
    from PIL import Image as PILImage
    w, h = PILImage.open(path).size
    width = width or TEXT_W
    height = width * h / w
    if height > max_h:
        height = max_h
        width = height * w / h
    return [KeepTogether([Image(str(path), width=width, height=height),
                          Paragraph(f"<b>그림 {_fig_no[0]}.</b> {caption}", S["caption"])])]


def table(rows, col_w=None, caption=None, header=True, align_right_from=None, font=8, keep=True):
    _tab_no[0] += 1 if caption else 0
    st_c = ParagraphStyle("c", parent=S["cell"], fontSize=font, leading=font * 1.32)
    st_h = ParagraphStyle("h", parent=S["cellb"], fontSize=font, leading=font * 1.32)
    data = []
    for i, r in enumerate(rows):
        data.append([Paragraph(str(c), st_h if (header and i == 0) else st_c) for c in r])
    ncol = len(rows[0])
    col_w = col_w or [TEXT_W / ncol] * ncol
    if sum(col_w) > TEXT_W * 1.001:
        col_w = [c * TEXT_W / sum(col_w) for c in col_w]
    t = Table(data, colWidths=col_w, repeatRows=1 if header else 0, hAlign="CENTER")
    style = [("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cfcabd")),
             ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
             ("TOPPADDING", (0, 0), (-1, -1), 2.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
             ("ROWBACKGROUNDS", (0, 1 if header else 0), (-1, -1),
              [colors.white, colors.HexColor(PANEL)])]
    if header:
        style.append(("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#122820")))
    t.setStyle(TableStyle(style))
    out = []
    if caption:
        out.append(Paragraph(f"<b>표 {_tab_no[0]}.</b> {caption}", S["caption"]))
    out.append(t)
    out.append(Spacer(1, 8))
    return [KeepTogether(out)] if (keep and len(rows) < 24) else out


def load(rel):
    """Read a FLAAP result text file (output/<run>/<name>.txt) into its contract dict."""
    p = OUT / rel
    if p.suffix == ".json":
        p = p.with_suffix(".txt")
    return read_result(p) if p.exists() else None


def mdinline(x):
    """Markdown inline text -> reportlab paragraph markup."""
    import re
    x = x.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    x = re.sub(r"`([^`]+)`", r"<font face='Consolas'>\1</font>", x)
    x = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", x)
    x = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<i>\1</i>", x)
    return x


def md_chapter(md_text, n):
    """Text of REPORT.md chapter ``## n. ...`` (without the next chapter)."""
    import re
    m = re.search(rf"^## {n}\. .*$", md_text, flags=re.M)
    if not m:
        return ""
    nxt = re.search(r"^## ", md_text[m.end():], flags=re.M)
    return md_text[m.start(): m.end() + (nxt.start() if nxt else len(md_text))]


def val_basis(md_text, n):
    """Capability / reference-level table of validation chapter n, parsed from REPORT.md."""
    import re
    ch = md_chapter(md_text, n)
    if not ch:
        return []
    rows = [["구분", "내용"]]
    m = re.search(r"\*\*검증 대상:\*\*\s*(.+)", ch)
    if m:
        rows.append(["<b>검증 대상</b>", mdinline(m.group(1))])
    for lab, pat in (("1순위 실험", "1순위 실험"), ("2순위 타 해석", "2순위 타 해석"), ("3순위 해석해", "3순위 해석해"),
                     ("자기일관성 (검증 근거 아님)", "자기일관성")):
        m = re.search(rf"^- \*\*{pat}[^*]*\*\* — (.+)$", ch, flags=re.M)
        if m:
            rows.append([f"<b>{lab}</b>", mdinline(m.group(1))])
    m = re.search(r"\*\*판정:\*\*\s*(.+)", ch)
    if m:
        rows.append(["<b>판정</b>", mdinline(m.group(1))])
    return table(rows, [34 * mm, 136 * mm], font=7.8) if len(rows) > 1 else []


def case_overview(md_text):
    """Rows of the overview table of REPORT.md ("## 요약": one row per validation case)."""
    ch = md_text[md_text.find("\n## 요약"):]
    ch = ch[: ch.find("\n## ", 5)]
    rows = [_md_cells(ln) for ln in ch.splitlines() if ln.startswith("|") and not set(ln) <= set("|-: ")]
    return rows if len(rows) > 1 else None


def case_total(md_text):
    """The counting sentence of REPORT.md ("사례 N건: 실험 비교 ...")."""
    m = _re.search(r"^사례 \d+건: .*$", md_text, flags=_re.M)
    return m.group(0) if m else ""


def fmt(x, nd=1):
    try:
        return f"{float(x):.{nd}f}"
    except (TypeError, ValueError):
        return "-"


# --------------------------------------------------------------------------- figures
def fig_architecture():
    fig, ax = plt.subplots(figsize=(9.2, 4.3))
    ax.set_axis_off()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 48)

    def box(x, y, w, h, title, sub, fc, tc="white"):
        ax.add_patch(matplotlib.patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                                                       fc=fc, ec="none"))
        ax.text(x + w / 2, y + h * 0.64, title, ha="center", va="center", color=tc, fontsize=8.6, weight="bold")
        ax.text(x + w / 2, y + h * 0.28, sub, ha="center", va="center", color=tc, fontsize=6.6)

    def arrow(x0, y0, x1, y1):
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color="#55605b", lw=1.0))

    box(1, 34, 21, 11, "Input", "flat config / Studio GUI", "#122820")
    box(1, 19, 21, 11, "Structure", "Goland, AGARD, plate FE\nNastran / ANSYS / Radioss / ccx\nSTL -> shell/solid FE", GREEN)
    box(1, 3, 21, 11, "Aero geometry", "surfaces, controls,\nsymmetry, stations", GREEN)
    box(27, 19, 18, 11, "Spline", "IPS / TPS / RBF\nbeam / legacy", BLUE)
    box(27, 3, 18, 11, "Aerodynamics", "VLM / UVLM, DLM, ZONA6\nTSD, Mach box, piston", BLUE)
    box(50, 11, 18, 11, "GAF  Q(k)", "modes, gust,\ncontrols, dCp", AMBER)
    box(50, 30, 18, 11, "Roger RFA", "state space\nx' = A x + B u", AMBER)
    box(73, 37, 25, 9, "Flutter", "PK / K / p, identification", "#2f3b36")
    box(73, 26.5, 25, 9, "Gust & maneuver", "1-cos, von Karman, CS-25.331", "#2f3b36")
    box(73, 16, 25, 9, "Static aeroelastic", "trim, divergence, reversal", "#2f3b36")
    box(73, 5.5, 25, 9, "Freeplay LCO / ASE", "describing fn, servo loops", "#2f3b36")
    box(73, -4, 25, 8, "Output contract", "TXT + PNG -> Studio, PDF", ACID, tc=INK)
    box(50, -4, 18, 8, "Whirl flutter", "rotor on pylon / mast", "#2f3b36")
    arrow(11.5, 34, 11.5, 30.5)
    arrow(22.5, 24.5, 26.5, 24.5)
    arrow(22.5, 8.5, 26.5, 8.5)
    arrow(36, 19, 36, 14.5)
    arrow(45.5, 8.5, 49.5, 14)
    arrow(45.5, 24.5, 49.5, 19)
    arrow(59, 22.5, 59, 29.5)
    for yy in (41.5, 31, 20.5, 10):
        arrow(68.5, 35.5 if yy > 25 else 16.5, 72.5, yy)
    ax.set_ylim(-5, 48)
    fig.tight_layout()
    p = FIG / "architecture.png"
    fig.savefig(p)
    plt.close(fig)
    return p


def _deformed_mesh_axes(ax, corners, h, scale, title, cmap="RdBu_r"):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    c = corners.copy()
    c[:, :, 2] += h * scale
    vmax = np.abs(h).max() or 1
    col = plt.get_cmap(cmap)(0.5 + 0.5 * h.mean(axis=1) / vmax)
    ax.add_collection3d(Poly3DCollection(c, facecolors=col, edgecolor="#2a2a2a", linewidths=0.12))
    pts = c.reshape(-1, 3)
    lo, hi = pts.min(0), pts.max(0)
    ext = np.maximum(hi - lo, 0.22 * (hi - lo).max())
    ctr = 0.5 * (lo + hi)
    for setter, i in ((ax.set_xlim, 0), (ax.set_ylim, 1), (ax.set_zlim, 2)):
        setter(ctr[i] - ext[i] / 2, ctr[i] + ext[i] / 2)
    ax.set_box_aspect(tuple(ext))
    ax.set_axis_off()
    ax.view_init(26, -128)
    ax.set_title(title, fontsize=8.5)


def fig_modes(run, name, nmax=4):
    m = load(f"{run}/modes.txt")
    a = load(f"{run}/aero_mesh.txt")
    if m is None or a is None or "aero_h" not in m:
        return None
    corners = np.array(a["corners"])
    H = np.array(m["aero_h"])
    n = min(nmax, H.shape[0])
    span = np.ptp(corners.reshape(-1, 3), axis=0).max()
    fig = plt.figure(figsize=(9.0, 2.6 if n <= 4 else 4.8))
    for i in range(n):
        ax = fig.add_subplot(1, n, i + 1, projection="3d")
        _deformed_mesh_axes(ax, corners, H[i], 0.16 * span, f"{m['labels'][i]}\n{m['freq_hz'][i]:.2f} Hz")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=0.9, wspace=0)
    p = FIG / f"modes_{name}.png"
    fig.savefig(p, bbox_inches="tight")
    plt.close(fig)
    return p


def fig_cp(run, name, k_target=0.1, modes=(0, 1)):
    cp = load(f"{run}/cp.txt")
    a = load(f"{run}/aero_mesh.txt")
    if cp is None or a is None:
        return None
    from matplotlib.collections import PolyCollection
    k = np.array(cp["k"])
    ik = int(np.argmin(np.abs(k - k_target)))
    corners = np.array(a["corners"])
    poly = corners[:, :, [1, 0]]                      # span to the right, chord downwards
    fig, axs = plt.subplots(1, 2 * len(modes), figsize=(9.2, 3.0))
    for j, im in enumerate(modes):
        for part, (key, lab) in enumerate((("re", "Re"), ("im", "Im"))):
            ax = axs[2 * j + part]
            v = np.array(cp[key])[ik, im]
            vmax = np.abs(v).max() or 1
            pc = PolyCollection(poly, array=v, cmap="RdBu_r", edgecolor="#555", linewidths=0.1)
            pc.set_clim(-vmax, vmax)
            ax.add_collection(pc)
            ax.autoscale_view()
            ax.invert_yaxis()
            ax.set_aspect("equal")
            ax.grid(False)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.set_title(f"{cp['modes'][im]}  {lab} ΔCp\nk = {k[ik]:.3f}", fontsize=8)
            fig.colorbar(pc, ax=ax, fraction=0.05, pad=0.02, shrink=0.8).ax.tick_params(labelsize=6)
    fig.tight_layout()
    p = FIG / f"cp_{name}.png"
    fig.savefig(p)
    plt.close(fig)
    return p


def fig_flutter_compare(run, name, vmax=None):
    fl = {m: load(f"{run}/flutter_{m}.txt") for m in ("pk", "k", "p")}
    fl = {m: d for m, d in fl.items() if d}
    if not fl:
        return None
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.6, 5.6), sharex=True)
    styles = {"pk": dict(lw=1.6, ls="-"), "k": dict(lw=0, marker="o", ms=2.2), "p": dict(lw=1.0, ls="--")}
    for m, d in fl.items():
        V = np.array(d["V"], dtype=float)
        g = np.array(d["g"], dtype=float)
        f = np.array(d["freq"], dtype=float)
        for b in range(g.shape[1]):
            c = SERIES[b % len(SERIES)]
            lab = f"{d['names'][b]}" if m == "pk" else None
            Vb = V[:, b] if V.ndim == 2 else V
            a1.plot(Vb, g[:, b], color=c, label=lab, **styles[m])
            a2.plot(Vb, f[:, b], color=c, **styles[m])
        for pnt in d["points"]:
            if pnt["kind"] == "flutter" and pnt["velocity"]:
                a1.plot(pnt["velocity"], 0, marker="*", ms=11, color=RED, mec="white", zorder=5)
    ref = fl.get("pk") or next(iter(fl.values()))
    vr = np.array(ref["V"], dtype=float).ravel()
    fr = np.array(ref["freq"], dtype=float)
    a2.set_xlim(vr.min(), vmax or vr.max())
    a2.set_ylim(0, 1.25 * np.nanmax(fr))
    a1.axhline(0, color="#333", lw=0.8)
    a1.set_ylim(-0.5, 0.25)
    a1.set_ylabel("damping g")
    a2.set_ylabel("frequency [Hz]")
    a2.set_xlabel("V [m/s]")
    h1, = a1.plot([], [], color="#444", lw=1.6, label="PK (line)")
    h2, = a1.plot([], [], color="#444", lw=0, marker="o", ms=3, label="K (dots)")
    h3, = a1.plot([], [], color="#444", lw=1, ls="--", label="p (dashed)")
    a1.legend(ncol=4, loc="lower left")
    fig.tight_layout()
    p = FIG / f"vg_{name}.png"
    fig.savefig(p)
    plt.close(fig)
    return p


def fig_tsd_steady(run="tsd_agard_steady"):
    d = load(f"{run}/tsd_steady.txt")
    if d is None:
        return None
    x = np.array(d["x"])
    y = np.array(d["y"])
    cp = np.array(d["cp"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4), gridspec_kw={"width_ratios": [1.15, 1]})
    Y = np.repeat(y[:, None], x.shape[1], axis=1)
    cs = a1.tricontourf(Y.ravel(), x.ravel(), cp.ravel(), levels=24, cmap="RdBu")
    a1.tricontour(Y.ravel(), x.ravel(), cp.ravel(), levels=[d["cp_star"]], colors=[INK], linewidths=1.0)
    a1.invert_yaxis()
    a1.set_aspect("equal")
    a1.set_xlabel("y [m]")
    a1.set_ylabel("x [m]")
    a1.set_title(f"upper-surface Cp, M = {d['mach']}  (black: Cp*)")
    a1.grid(False)
    fig.colorbar(cs, ax=a1, shrink=0.85)
    for j in np.linspace(0, len(y) - 1, 4).astype(int):
        xc = (x[j] - x[j].min()) / max(np.ptp(x[j]), 1e-12)
        a2.plot(xc, cp[j], label=f"y = {y[j]:.2f} m")
    a2.axhline(d["cp_star"], color=RED, ls="--", lw=0.9, label="Cp* (sonic)")
    a2.invert_yaxis()
    a2.set_xlabel("x / c")
    a2.set_ylabel("Cp")
    a2.legend()
    a2.set_title("chordwise Cp (NACA 65A004, alpha = 0)")
    fig.tight_layout()
    p = FIG / "tsd_steady.png"
    fig.savefig(p)
    plt.close(fig)
    return p


def fig_timehist(run, fname, keys, name, title=None, ncol=1):
    d = load(f"{run}/{fname}")
    if d is None:
        return None
    t = np.array(d["t"], dtype=float)
    keys = [k for k in keys if k in d["series"]]
    n = len(keys)
    fig, axs = plt.subplots(n, 1, figsize=(7.6, 1.35 * n + 0.6), sharex=True, squeeze=False)
    for i, k in enumerate(keys):
        a = axs[i, 0]
        a.plot(t, np.array(d["series"][k], dtype=float), color=SERIES[i % len(SERIES)], lw=1.2)
        a.set_ylabel(k, fontsize=7.5)
    axs[-1, 0].set_xlabel("t [s]")
    if title:
        axs[0, 0].set_title(title)
    fig.tight_layout()
    p = FIG / f"th_{name}.png"
    fig.savefig(p)
    plt.close(fig)
    return p


def fig_curves(run, fname, keys, name, title=None, normalise=False):
    d = load(f"{run}/{fname}")
    if d is None:
        return None
    x = np.array(d["x"], dtype=float)
    fig, ax = plt.subplots(figsize=(7.0, 3.2))
    for i, k in enumerate(keys or list(d["curves"])):
        if k not in d["curves"]:
            continue
        y = np.array(d["curves"][k], dtype=float)
        if normalise:
            y = y / (np.nanmax(np.abs(y)) or 1)
        ax.plot(x, y, label=k, color=SERIES[i % len(SERIES)], lw=1.3, marker="o" if x.size < 30 else None, ms=3)
    if d.get("logy"):
        ax.set_yscale("log")
        ax.set_xscale("log")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(matplotlib.ticker.LogFormatter(labelOnlyBase=True))
    ax.set_xlabel(d.get("xlabel", ""))
    ax.set_ylabel(d.get("ylabel", "") + (" (normalised)" if normalise else ""))
    if title:
        ax.set_title(title)
    ax.legend(ncol=2)
    fig.tight_layout()
    p = FIG / f"cv_{name}.png"
    fig.savefig(p)
    plt.close(fig)
    return p


# --------------------------------------------------------------------------- page templates
class Doc(BaseDocTemplate):
    def __init__(self, path):
        super().__init__(str(path), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=22 * mm,
                         bottomMargin=18 * mm, title="FLAAP 기술 백서", author="FLAAP project",
                         subject="Aeroelastic analysis: capabilities, theory, validation")
        frame = Frame(MARGIN, 18 * mm, TEXT_W, PAGE_H - 40 * mm, id="f")
        cover = Frame(0, 0, PAGE_W, PAGE_H, id="c", leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        self.addPageTemplates([PageTemplate("cover", [cover], onPage=self._cover),
                               PageTemplate("normal", [frame], onPage=self._normal)])

    def _cover(self, c, doc):
        c.saveState()
        c.setFillColor(colors.HexColor("#122820"))
        c.rect(0, 0, PAGE_W, PAGE_H, stroke=0, fill=1)
        c.setFillColor(colors.HexColor(ACID))
        c.rect(MARGIN, PAGE_H - 62 * mm, 26 * mm, 2.2 * mm, stroke=0, fill=1)
        c.setFillColor(colors.white)
        c.setFont("MalgunBd", 40)
        c.drawString(MARGIN, PAGE_H - 85 * mm, "FLAAP")
        c.setFont("MalgunBd", 20)
        c.drawString(MARGIN, PAGE_H - 100 * mm, "공탄성 해석 프로그램 기술 백서")
        c.setFont("Malgun", 11.5)
        c.setFillColor(colors.HexColor("#c9d6cf"))
        c.drawString(MARGIN, PAGE_H - 112 * mm, "Flutter, Loads & Aeroelastic Analysis Program (Python edition)")
        c.drawString(MARGIN, PAGE_H - 119 * mm, "기능 · 이론 · 검증 결과")
        img = FIG / "cover_modes.png"
        if img.exists():
            c.drawImage(str(img), MARGIN - 4 * mm, 52 * mm, width=PAGE_W - 2 * MARGIN + 8 * mm,
                        height=(PAGE_W - 2 * MARGIN + 8 * mm) * 0.42, mask="auto")
        c.setFont("Malgun", 9)
        c.setFillColor(colors.HexColor("#9fb3aa"))
        c.drawString(MARGIN, 36 * mm, "DLM / ZONA6-type wing-body · VLM / UVLM · TSD · Mach box / piston · PK / K / p flutter")
        c.drawString(MARGIN, 30 * mm, "Roger RFA · gust · trim · maneuver · control-surface freeplay · aeroservoelasticity · whirl flutter")
        c.drawString(MARGIN, 24 * mm, "Nastran / ANSYS / OpenRadioss / CalculiX / gmsh / STL / STEP structural models")
        c.drawString(MARGIN, 16 * mm, time.strftime("%Y년 %m월"))
        c.restoreState()

    def _normal(self, c, doc):
        c.saveState()
        c.setStrokeColor(colors.HexColor("#cfcabd"))
        c.setLineWidth(0.5)
        c.line(MARGIN, PAGE_H - 15 * mm, PAGE_W - MARGIN, PAGE_H - 15 * mm)
        c.setFont("MalgunBd", 8)
        c.setFillColor(colors.HexColor(GREEN))
        c.drawString(MARGIN, PAGE_H - 13 * mm, "FLAAP")
        c.setFont("Malgun", 8)
        c.setFillColor(colors.HexColor(GREY))
        c.drawString(MARGIN + 13 * mm, PAGE_H - 13 * mm, "공탄성 해석 프로그램 기술 백서")
        c.drawRightString(PAGE_W - MARGIN, 10 * mm, f"{doc.page}")
        c.restoreState()

    def afterFlowable(self, flowable):
        if isinstance(flowable, Paragraph):
            st = flowable.style.name
            if st in ("h1", "h2"):
                lvl = 0 if st == "h1" else 1
                txt = flowable.getPlainText()
                key = f"h{id(flowable)}"
                self.canv.bookmarkPage(key)
                self.canv.addOutlineEntry(txt, key, level=lvl, closed=lvl > 0)
                self.notify("TOCEntry", (lvl, txt, self.page, key))


def H1(t):
    return [CondPageBreak(60 * mm), Paragraph(t, S["h1"])]


def H2(t):
    return [CondPageBreak(70 * mm), Paragraph(t, S["h2"])]


def H3(t):
    return [CondPageBreak(75 * mm), Paragraph(t, S["h3"])]


# --------------------------------------------------------------------------- content
def runs_summary():
    p = OUT / "run_all_summary.txt"
    if not p.exists():
        return {}
    out = {}
    for r in read_result(p).get("runs") or []:
        r = dict(r)
        rt = Path(r["output_dir"]) / "results.txt" if r.get("output_dir") else None
        r["summary"] = read_result(rt, "results").get("summary", {}) if rt and rt.exists() else {}
        out[r["config"]] = r
    return out


def sec_summary(R, md):
    s = []
    s += H1("요약")
    s.append(P(
        "FLAAP(Flutter, Loads &amp; Aeroelastic Analysis Program)는 원래 Fortran으로 작성된 아음속 공탄성 해석 "
        "코드를 Python으로 완전히 재구현하고, 천음속·초음속 공력, 날개-동체 패널법, VLM/UVLM 시간영역 공력, 시간영역 하중, "
        "정적 공탄성, 조종면 비선형성, 공력-서보-탄성(ASE), 프로펠러·로터 whirl flutter, 상용 FE 결과 연동 및 형상 기반 "
        "모달 해석까지 확장한 통합 공탄성 해석 "
        "환경이다. 이 문서는 (1) FLAAP이 현재 수행하는 기능, (2) 각 기능의 이론적 근거, (3) 풍동 시험, 독립 해석, 해석해에 대한 "
        "검증 결과의 순서로 구성되며 검증 결과로 끝난다."))
    s.append(P("<b>FLAAP으로 할 수 있는 일</b>", "h3"))
    s += table([
        ["활용 목적", "사용 기능 (model / mode)", "얻는 결과"],
        ["플러터·발산 속도 예측<br/>(아음속)", "flutter / pk, k, p (DLM)", "플러터 속도·진동수, V-g / V-f 곡선, 발산 속도"],
        ["천음속 플러터 경계", "tsd / steady, gaf, flutter", "충격파 위치·CL이 포함된 정상 해, 천음속 플러터 속도"],
        ["Mach 1, 초음속 플러터", "flutter (sonic, zona7, Mach box, 피스톤 이론)", "M ≥ 1 플러터 속도, 패널 플러터"],
        ["동체가 있는 기체의 플러터", "flutter (aero_method zona6 / auto)", "날개-동체 간섭이 포함된 GAF와 플러터 속도"],
        ["비정상 공기력 표 생성", "flutter / gaf, tsd / gaf, uvlm / harmonic",
         "모드·돌풍·조종면 GAF 표 Q(k), 모드별 ΔCp (외부 해석·제어 설계용)"],
        ["프로펠러·로터 whirl flutter", "whirl / forward, upward, airframe", "피벗 강성·로터 회전수에 대한 whirl 안정 경계, 근궤적"],
        ["저속 하중과 와류 후류 효과", "uvlm / steady, impulsive, harmonic, gust, flutter", "CL, 유도항력, 스팬 하중, 비선형 시간응답, UVLM 플러터"],
        ["돌풍 하중 (CS-25.341)", "gust / discrete, continuous, matched_filter", "1-cos 돌풍 포락선, 임계 돌풍 길이, 난류 응답 Ā, N<sub>0</sub>"],
        ["기동 하중 (CS-25.331(c)), 지령 기동", "maneuver / checked, abrupt, command",
         "하중배수, 조종 입력(지령 표 + 3차 작동기), 단면 하중 시간응답; 자유 비행체(체축 강체 자유도)"],
        ["1-g 트림, 하중 조사, 조종 효율·역전", "trim / static, survey, derivatives, control, divergence", "트림 자세와 조종면 각, 발산 동압, 역전 속도"],
        ["조종면 freeplay 허용 한도", "freeplay / describing_function, time, bifurcation", "LCO 진폭-속도 곡선, 이력(hysteresis), 시간 응답"],
        ["플러터 억제·돌풍 완화 제어 설계", "ase / flutter_suppression, margins, gla, force, matched_filter", "폐루프 플러터 속도, Nyquist / Bode 안정여유, 제어기를 켠 돌풍·외력·장착물 분리 하중"],
        ["실제 형상 모델 해석", "modal + structure = nastran, ansys, openradioss, calculix, stl, gmsh",
         "외부 FE 결과 또는 형상 + 물성에서 구조 모달 모델 구성, 이후 모든 해석에 연결"],
        ["원본 Fortran 결과 재현", "python -m flaap legacy", "원본 입력덱 실행, 원본과 같은 형식의 출력"],
    ], [42 * mm, 62 * mm, 66 * mm], caption="활용 목적별 FLAAP 기능 (이론은 3장, 입력·출력 키는 2.4, 2.6절)", font=7.8)
    s.append(P("<b>현재 다루지 않는 것.</b> 플러터 이후의 LCO는 조종면 힌지 비선형(freeplay, bilinear, preloaded)에 한정된다. "
               "공력 비선형(충격파 진동, 실속)이나 날개 구조의 기하 비선형에 의한 LCO는 아직 포함하지 않는다. 점성 효과는 TSD 경로에서 부착 유동의 난류 경계층까지만 다룬다(2.9절)."))
    s.append(CondPageBreak(110 * mm))
    s.append(P("<b>검증 요약</b> (검증 대상 기능별, 비교 기준 우선순위: 실험 &gt; 타 해석 &gt; 해석해)", "h3"))
    s.append(P(mdinline(case_total(md)) + " 사례별 수치, 맞지 않는 항목의 이유, 외부 기준이 없는 기능은 4장에 있다."))
    s += chapter_table(md, "기능별 비교 사례 수와 판정 (#n: 사례 번호)")
    return s


def sec_intro():
    s = []
    s += H1("1. 개요")
    s.append(P(
        "공탄성(aeroelasticity)은 구조의 탄성 변형, 관성력, 공기력이 상호작용하는 현상이다. 항공기 설계에서는 "
        "플러터(동적 불안정), 발산(정적 불안정), 돌풍과 기동에 의한 동하중, 조종면 효율 저하, 그리고 제어계가 "
        "개입하는 공력-서보-탄성(ASE) 문제를 인증 단계(CS/FAR 25.629, 25.341, 25.331)에서 모두 다뤄야 한다."))
    s.append(P(
        "원본 FLAAP은 DLM 기반 일반화 공기력 계산과 PK 플러터 해석을 수행하는 Fortran 프로그램이었으며, 일부 "
        "루틴은 목적 파일만 남아 있었다. Python 판은 다음을 목표로 재설계되었다."))
    s += bullets([
        "원본 입력덱(LEE_input.txt, M_K.txt, MODESHAPE_input.txt)을 그대로 읽어 동일한 결과를 재현할 것",
        "공력(DLM/TSD/UVLM/초음속) - 구조(FE/외부 모달) - 해석(플러터/하중/트림/ASE)을 독립 모듈로 분리하고, 동일한 "
        "일반화 공기력 표 Q(k)를 모든 해석이 공유할 것",
        "평문 설정 파일 하나로 해석을 정의하고 사전검증(preflight) 후 실행하며, 결과는 입력과 같은 key-value 문법의 TXT 계약으로 "
        "출력하여 GUI와 보고서가 같은 데이터를 쓰도록 할 것",
        "공개된 실험과 다른 해석 코드의 결과로 검증하고, 입력 파일과 비교 과정을 다시 실행할 수 있게 남길 것",
    ])
    s.append(P("<b>문서 구성.</b> 2장은 현재 기능(해석 경로, 공력·구조 모델, 입출력, GUI, 예제, 적용 범위), 3장은 각 기능의 이론, "
               "4장은 검증 결과이다. 4장은 기능별로 비교 기준(실험, 타 해석, 해석해)과 수치, 차이가 나는 이유를 보인다."))
    s.append(P("좌표계와 단위: x 하류, y 우측(스팬), z 위, SI 단위. 조화 운동은 e<super>iωt</super>, 무차원 "
               "진동수 k = ωb/V (b: 기준 반코드). 조종면 변위는 뒷전 아래(TE down)가 양이다."))
    return s


def sec_func_overview():
    s = []
    s += H1("2. 기능")
    s.append(P(
        "이 장은 FLAAP이 현재 수행할 수 있는 해석을 정리한다. 모든 해석은 하나의 평문 설정 파일의 <font face='Consolas'>model</font>"
        "(해석 경로)과 <font face='Consolas'>mode</font>(경로 내 연산)로 선택하며, 구조 모델, 공력 모델, 해석 모듈은 "
        "서로 독립적으로 조합된다. 이론적 배경은 3장, 정확도 검증은 4장에 있다."))
    s += H2("2.1 해석 경로와 연산")
    s += table([
        ["model", "mode", "수행 내용 / 주요 출력"],
        ["modal", "analysis, correlation, update, static", "구조 모달 모델 구성: 진동수, 일반화 질량, 모드형상(프리셋, 판·쉘·고체 FE, Nastran / ANSYS / OpenRadioss / "
                              "CalculiX 입력, STL / STEP / gmsh 형상 + 물성). 지상 진동 시험과의 비교(MAC)와 모델 보정, 입력덱 하중의 정적 해석과 요소 응력"],
        ["aero", "steady", "강체 평면형의 정상 VLM 하중 케이스(받음각, 조종면 변위, 캠버): CL, 유도항력 CDi(Trefftz 면), "
                           "CD = c<sub>d0</sub> + CDi, Cm, 롤 모멘트, 양력·항력·모멘트, 스팬 하중, ΔCp, 미계수, 받음각 스윕과 항력 극곡선"],
        ["flutter", "pk, k, p, g, all, gaf, uq", "PK / K(V-g) / p / g 방법 플러터. 플러터·발산 자동 식별, V-g / V-f 곡선, 원본 형식 출력. "
                                          "gaf: 비정상 GAF 표 Q(k)(모드별, 돌풍 열, 조종면)와 모드별 ΔCp만 출력. uq: 강성 산포에 따른 플러터 속도 분포"],
        ["gust", "discrete, continuous, matched_filter",
         "CS-25.341 1-cos 돌풍 포락선과 임계 돌풍 길이, 연속 난류 PSD, Ā, N<sub>0</sub>, 하중별 최악 돌풍(정합 필터). "
         "시간영역(RFA) 또는 주파수영역(공력 표 직접 사용) 해법"],
        ["trim", "static, survey, derivatives, divergence, control, loads",
         "전기체 정적 공탄성 트림(받음각, 옆미끄럼, 각속도, 조종면), V-n 선도의 하중 조사, 강체·유연 미계수와 정적 여유, 발산 동압, "
         "조종 효율 / 역전, 절점 하중과 요소 응력"],
        ["maneuver", "checked, abrupt, command",
         "CS-25.331(c) 체크 / 급격 피치 기동 / 임의 지령(command_table, actuator) 기동: 하중배수, 조종 입력, "
         "단면 하중 시간응답"],
        ["tsd", "steady, gaf, flutter", "3-D 천음속 TSD: 두께·캠버·받음각 비선형 평균유동(충격파 위치, CL, 받음각 스윕), 시간선형화 GAF, "
                                        "TSD 기반 PK 플러터(받음각 평균유동 포함)"],
        ["uvlm", "steady, impulsive, harmonic, gust, flutter", "정상 VLM(CL, 유도항력, 스팬하중, 공력중심), 비선형 UVLM 시간영역 "
                                                              "(급출발, 조화 피치·플런지, 돌풍, 자유후류), 선형 UVLM GAF + PK / 이산시간 플러터"],
        ["freeplay", "describing_function, time, bifurcation", "조종면 freeplay LCO: 기술함수 진폭-속도 곡선, 시간적분, 분기·이력 스윕"],
        ["ase", "flutter_suppression, margins, mimo_margins, gla, turbulence, matched_filter, force, response, statespace, flutter_freq, synthesis",
         "작동기·센서·제어기 블록의 폐루프: 플러터 억제, 단일·다변수 안정여유, 돌풍 하중 완화, 폐루프 난류 응답과 하중별 최악 돌풍, 외력·장착물 분리 하중, 지령 응답, "
         "상태공간 행렬 출력, 공력 표를 직접 쓰는 폐루프 p-k, LQR / LQG / H∞ 제어기 설계"],
        ["whirl", "forward, upward, airframe", "탄성 파일런·마스트 위 로터의 whirl flutter(강체 블레이드, 힌지 또는 짐벌 플래핑 블레이드, "
                                     "자이로 연성, 날개요소 허브 하중). airframe: 유연 기체 위 로터와 날개 공력의 결합"],
        ["transient", "force, eject, frequency", "절점 외력의 시간 이력과 장착물 분리에 대한 유연 기체 응답과 단면 하중, 조화 외력·조종면 입력의 주파수 응답"],
    ], [20 * mm, 38 * mm, 112 * mm], caption="해석 경로(model)와 연산(mode)", font=7.8)
    s += H3("공력 모델 (aero_method)")
    s += table([
        ["aero_method", "적용 범위", "특징"],
        ["auto (기본)", "모든 M", "M &lt; 1: 동체(bodyN 또는 자동 생성 동체 판)가 있으면 zona6, 없으면 dlm. M = 1: sonic. M &gt; 1: zona7 (둘 다 동체 포함)"],
        ["dlm", "아음속 선형 M &lt; 1", "Albano-Rodden 이중격자법, 조종면·돌풍 열 포함 (동체는 평판으로 근사)"],
        ["zona6", "아음속 선형 M &lt; 1", "날개-동체 패널법: DLM 날개 + 3-D 소스 패널 동체(축대칭 회전체), 간섭 연성"],
        ["tsd", "천음속 (M ≈ 0.9-1.0)", "비선형 평균유동 위 시간선형화(비점성, 선택하면 경계층 결합), 받음각·캠버 평균유동 선택. 날개 하나"],
        ["uvlm", "비압축성 M = 0", "선형화 UVLM 상태공간(GAF + 이산시간 플러터)"],
        ["machbox / piston", "초음속 M &gt; 1", "Mach box(Evvard 끝단 효과 포함) / 피스톤 이론(1·3차, Van Dyke)"],
        ["zona7", "초음속 M &gt; 1", "ZONA51형 등압 패널법: 서로 간섭하는 여러 양력면, 비공면 배치"],
        ["sonic", "M = 1", "등압 패널법의 M → 1 극한(충격파·두께 없음)"],
        ["strip", "M &lt; 1, 2-D 극한", "Theodorsen / Sears 띠이론: 플러터, 트림, 돌풍, 과도응답, ASE, 기동, 유격. CAERO4 카드도 이 방법으로 읽는다"],
    ], [34 * mm, 42 * mm, 94 * mm], caption="공력 모델 선택", font=7.8)
    s += H3("구조 입력 (structure)")
    s += table([
        ["structure", "내용"],
        ["goland, goland_ctrl, agard445, demo_aircraft", "내장 모델: Goland 보(조종면 포함 선택), AGARD 445.6 약화 모델 3, 날개 + 꼬리 데모 항공기"],
        ["plate", "MITC4 직교이방성 판 사다리꼴 날개(요소 수, 두께, 재료 지정)"],
        ["nastran, ansys", "SOL 103 .f06 고유벡터 + GRID, 또는 벌크 덱(.bdf)을 읽어 FLAAP이 직접 고유치 해석 / ANSYS 모달 listing, PRNSOL, Workbench 텍스트, .cdb, .rst"],
        ["openradioss, openradioss_eig", "입력덱(/NODE, /SHELL, /SH3N, /BRICK, /TETRA)에서 FE 재구성 후 고유치 해석 / Radioss /EIG 결과(VTK)"],
        ["calculix", "*FREQUENCY .frd(short / long ASCII) + .dat 고유치 표"],
        ["stl, geometry, gmsh", "STL / STEP 형상 + 물성 → 쉘 또는 tet10 / gmsh .geo, .msh, CAD → quad4·tri3·tet10(Physical 그룹 구속, 두께)"],
        ["legacy", "원본 Fortran 입력덱(LEE_input.txt, M_K.txt, MODESHAPE_input.txt, atmosphere_input.txt)"],
    ], [58 * mm, 112 * mm], caption="구조 모델 입력 경로", font=7.8)
    s.append(P(
        "구조-공력 연성은 스플라인(ips, tps, rbf, beam, legacy, auto)으로 선택하고, 상태공간 해석에는 Roger RFA(지연항 수 nlag)를 쓴다. "
        "파이썬 API(<font face='Consolas'>flaap.*</font>)로 같은 기능을 직접 호출할 수 있으며, "
        "<font face='Consolas'>python -m flaap</font> 명령줄(run, legacy, mesh, f06, validate)과 "
        "FLAAP Studio GUI도 같은 실행 경로를 쓴다."))
    return s

def _esc(x):
    return str(x).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def sec_input_keys():
    """2.4 input keys, generated from flaap.launcher.specs (single source of truth)."""
    from flaap.launcher.specs import BASE_DEFAULTS, COMMON_KEYS, INDEXED_PATTERNS, ROUTES
    from flaap.launcher.parser import format_value
    s = []
    s += H2("2.4 입력 키 설명")
    s.append(P(
        "입력 키는 launcher의 단일 정의(<font face='Consolas'>flaap/launcher/specs.py</font>)에서 자동으로 가져온 것이며 "
        "전체 목록은 docs/CONFIGURATION.md와 <font face='Consolas'>--describe &lt;model&gt;</font>으로도 볼 수 있다. "
        "아래 표는 각 키를 처음 정의하는 경로 순서(modal, aero, flutter, ...)로 한 번씩만 싣고, "
        "'사용 경로' 열에 그 키가 유효한 경로를 적었다. 키 이름과 값은 소문자로 읽히며 경로 키(structure_file 등)만 대소문자를 유지한다. "
        "목록 값은 쉼표로 구분한다(예: <font face='Consolas'>velocities 60, 260, 101</font>은 시작, 끝, 개수). "
        "키 설명 문구는 specs.py의 원문(영문)을 그대로 쓴다."))
    s += H3("모든 경로 공통 키")
    kor = {
        "model": "해석 경로 선택: modal, aero, flutter, gust, trim, maneuver, tsd, uvlm, freeplay, ase, whirl (필수)",
        "mode": "경로 안의 연산(생략하면 그 경로의 첫 번째 mode)",
        "title": "케이스 제목(대소문자 유지, results.txt에 기록)",
        "output_dir": "출력 폴더(기본 output/&lt;설정 파일 이름&gt;)",
        "plots": "PNG 그림 생성 여부(기본 true)",
        "verbose": "진행 상황 출력 여부(기본 true)",
        "output_json": "모든 결과 파일을 JSON으로도 저장(기본은 텍스트만)",
    }
    rows = [["키", "유형", "설명"]]
    for k, (desc, typ) in COMMON_KEYS.items():
        rows.append([f"<font face='Consolas'>{k}</font>", typ, kor.get(k, _esc(desc))])
    s += table(rows, [30 * mm, 14 * mm, 126 * mm], font=7.6, caption="모든 경로 공통 키")
    s += H3("인덱스 키: 양력면, 조종면, 하중 단면")
    idx_kor = {
        "surface": "양력면 정의. 키 이름 surface1, surface2, ... 값은 이름, 뿌리 앞전 좌표(rlex, rley, rlez), 뿌리 코드, "
                   "끝 앞전 좌표(tlex, tley, tlez), 끝 코드, 코드 방향 분할 수(nchord), 스팬 방향 분할 수(nspan)",
        "control": "조종면 정의. 이름, 소속 양력면 이름, 힌지선 위치(코드 비 0-1), 스팬 시작과 끝 비율(eta0, eta1), "
                   "선택: 이득(gain, 부호 포함), antisym(좌우 반대칭). 같은 이름의 여러 줄은 하나의 연동 조종면"
                   "(ZAERO AESLINK에 해당)이 된다. 뒷전 내림이 양(+)",
        "station": "하중 회수 단면. 이름, 단면 위치(px, py, pz), 단면 법선 축(ax, ay, az), "
                   "선택: 양력면 이름 접두어 목록(그 면의 패널만 합산, 예: 주익 뿌리 단면에서 꼬리날개 제외)",
        "control_link": "이미 정의된 조종면들을 이득과 함께 묶은 하나의 입력(Nastran AELINK에 해당). 새 이름, 조종면, "
                        "이득, 조종면, 이득, ... 구조 모델에서 가져온 조종면(예: V-꼬리 좌우 러더베이터 4개를 pitch로)을 "
                        "trim·maneuver의 control로 쓸 때 사용한다. 묶인 열 = Σ 이득 × 각 조종면 열이고 원래 조종면도 그대로 남는다",
        "body": "ZONA6 세장체(동체·포드). 이름, 기수 x, y, z, 길이, 반지름, 선택: 형상(ellipsoid, ogive, cylinder)",
    }
    rows = [["키 패턴", "값 (순서대로)", "설명"]]
    for k, (_, fields) in INDEXED_PATTERNS.items():
        rows.append([f"<font face='Consolas'>{k}N</font>", _esc(fields), idx_kor.get(k, "")])
    s += table(rows, [24 * mm, 56 * mm, 90 * mm], font=7.4, caption="인덱스 키(surfaceN, controlN, control_linkN, stationN, bodyN)")

    order = ["modal", "aero", "flutter", "gust", "trim", "maneuver", "tsd", "uvlm"]
    keys_of, defs_of = {}, {}
    for n in order:
        sp = ROUTES[n]
        ks = {}
        for g in sp.key_groups:
            ks.update(g)
        for ck in COMMON_KEYS:
            ks.pop(ck, None)
        keys_of[n] = ks
        d = dict(BASE_DEFAULTS)
        d.update(sp.defaults)
        defs_of[n] = d
    seen = set()
    titles = {
        "modal": "구조 모델과 공통 해석 키 (modal 경로에서 정의, 대부분의 경로가 공유)",
        "aero": "정적 공력(VLM) 하중 케이스 키 (aero 경로에서 처음 정의)",
        "flutter": "비정상 공력(GAF)과 플러터 해석 키",
        "gust": "돌풍 해석 키",
        "trim": "트림, 발산 키",
        "maneuver": "기동 해석 키",
        "tsd": "천음속 TSD 키",
        "uvlm": "VLM / UVLM 키",
    }
    for n in order:
        new = [k for k in keys_of[n] if k not in seen]
        if not new:
            continue
        s += H3(titles[n])
        rows = [["키", "유형", "기본값", "사용 경로", "설명"]]
        for k in new:
            desc, typ = keys_of[n][k]
            users = [r for r in order if k in keys_of[r]]
            use = "전체(modal-uvlm)" if len(users) == len(order) else ", ".join(users)
            dv = [defs_of[u].get(k) for u in users]
            dv = [format_value(v) for v in dv if v is not None]
            dtxt = "" if not dv else (dv[0] if len(set(dv)) == 1 else "경로별 상이")
            rows.append([f"<font face='Consolas'>{k}</font>", typ, _esc(dtxt), use, _esc(desc)])
        seen.update(new)
        s += table(rows, [27 * mm, 12 * mm, 20 * mm, 24 * mm, 87 * mm], font=6.9,
                   caption=titles[n] + f" ({len(new)}개)", keep=False)
    for n, ttl in (("freeplay", "조종면 freeplay LCO 키 (freeplay 경로 전용 플랜트)"),
                   ("ase", "공력-서보-탄성 키 (ase 경로 전용 플랜트)"),
                   ("whirl", "프로펠러·로터 whirl flutter 키 (whirl 경로 전용)")):
        sp = ROUTES[n]
        d = dict(BASE_DEFAULTS)
        d.update(sp.defaults)
        ks = {}
        for g in sp.key_groups:
            ks.update(g)
        for ck in COMMON_KEYS:
            ks.pop(ck, None)
        rows = [["키", "유형", "기본값", "설명"]]
        for k, (desc, typ) in ks.items():
            dv = d.get(k)
            rows.append([f"<font face='Consolas'>{k}</font>", typ, _esc(format_value(dv)) if dv is not None else "", _esc(desc)])
        s += H3(ttl)
        s += table(rows, [30 * mm, 12 * mm, 22 * mm, 106 * mm], font=7.0, caption=ttl)
    rows = [["model", "mode", "필수 키"]]
    for n, sp in ROUTES.items():
        for m, r in sp.required_by_mode.items():
            if r:
                rows.append([n, m, _esc(", ".join(r))])
    if len(rows) > 1:
        s += H3("mode별 필수 키")
        s += table(rows, [26 * mm, 40 * mm, 104 * mm], font=7.6, caption="경로, mode별로 반드시 지정해야 하는 키")
    return s


def sec_output_keys():
    """2.6 output files and their keys."""
    s = []
    s += H2("2.6 출력 키 설명")
    s.append(P(
        "모든 출력 파일은 2.5절의 문법으로 쓰이며, 아래 표의 키는 <font face='Consolas'>flaap.io.results_txt.read_result</font>로 "
        "읽는다. 각 파일의 첫 줄 <font face='Consolas'>kind</font> 값이 파일 종류이고, "
        "뷰어(Studio, 본 백서)는 results.txt의 artifacts 표에 적힌 kind로 표시 방법을 정한다."))
    s += H3("출력 폴더에 항상 생기는 파일")
    s += table([
        ["파일", "kind", "내용"],
        ["results.txt", "results", "실행 기록: 상태, 요약값(summary.*), 산출물 목록(artifacts 표)"],
        ["config_resolved.txt", "config", "기본값을 채운 전체 설정(그대로 다시 실행 가능)"],
        ["log.txt", "-", "솔버 진행 로그"],
        ["figures/*.png", "figure", "matplotlib 그림(plots false이면 생략)"],
    ], [38 * mm, 22 * mm, 110 * mm], font=7.8, caption="항상 생성되는 파일")
    s += H3("results.txt의 키")
    s += table([
        ["키", "설명"],
        ["<font face='Consolas'>kind</font>", "항상 results"],
        ["<font face='Consolas'>title, model, mode</font>", "케이스 제목과 실행한 경로, mode"],
        ["<font face='Consolas'>status</font>", "ok 또는 error. error이면 error 키에 트레이스백"],
        ["<font face='Consolas'>elapsed_s, created, config</font>", "계산 시간 [s], 생성 시각, 설정 파일 경로"],
        ["<font face='Consolas'>summary.*</font>", "경로별 요약값(아래 표). 중첩 값은 점으로 이은 키(summary.flutter_pk.velocity)"],
        ["<font face='Consolas'>table artifacts</font>", "산출물 목록: file, kind, title. kind는 config, modes, aero_mesh, cp, gaf, flutter, "
                                                        "timehist, curves, tsd_steady, table, text, figure"],
    ], [58 * mm, 112 * mm], font=7.8, caption="results.txt 키")
    s += H3("해석 결과 파일과 주요 키")
    s += table([
        ["파일 (kind)", "키 / 표", "설명"],
        ["modes.txt (modes)", "name, structure, n_modes, n_nodes", "모델 이름, 구조 입력 종류와 크기"],
        ["", "table modes", "mode, label, freq_hz, omega_rad_s, gen_mass: 진동수와 일반화 질량"],
        ["", "table nodes / edges / quads / tris", "구조 절점 좌표 x y z와 연결 정보(1부터 시작하는 절점 번호)"],
        ["", "table shape.N", "N번째 모드의 절점 변위 ux uy uz(최대값 1로 정규화)"],
        ["", "table aero_h.N", "N번째 모드의 공력 박스 네 모서리의 법선 변위 h1-h4(스플라인 결과)"],
        ["aero_mesh.txt (aero_mesh)", "surfaces, symmetry, bref, mach, controls, n_boxes", "공력 격자 요약"],
        ["", "table boxes", "box, surface, area, 배치점 xc yc zc, 네 모서리 x1..z4, ctrl:&lt;이름&gt;(조종면 소속 여부)"],
        ["cp.txt (cp)", "mach, bref, modes, k, n_boxes", "압력 분포 조건. modes 마지막 값이 gust이면 돌풍 열 포함. "
                                                         "aero steady는 하중 케이스, 받음각·조종면·캠버 단위 열(모드 열 없음)"],
        ["", "table cp.N", "N번째 환산진동수의 박스별 ΔCp(re:&lt;모드&gt;, im:&lt;모드&gt;). 일반화 좌표 단위당 압력차"],
        ["gaf_table.txt (gaf)", "k, Q, Qg, mach, bref, names", "복소 GAF Q(k)(F = qQη)와 돌풍 열. aero_method와 무관한 같은 배치"],
        ["flutter_&lt;pk|k|p&gt;.txt (flutter)", "method, density, bref, g_struct, names, n_velocities", "해석 방법, 밀도, 기준 길이, 구조 감쇠, 가지 이름"],
        ["", "table points", "플러터, 발산 교차점: kind, branch, velocity, freq_hz, k, density "
                             "(kind: flutter, divergence, unstable-at-start, hump-recovery, weak-crossing)"],
        ["", "table branch.N", "N번째 가지의 V, g(= 2ζ), freq_hz, k"],
        ["", "table point_mode.N", "N번째 임계점의 플러터 모드형상: 모드별 복소 진폭(re, im, 최대 성분 = 1)과 참여율"],
        ["timehist_&lt;이름&gt;.txt (timehist)", "meta.*, units.*, series", "사례 정보(돌풍 길이 H, 속도 등), 단위, 계열 이름"],
        ["", "table timehist", "t와 각 계열의 시간 응답"],
        ["spanload_&lt;이름&gt;.txt (spanload)", "method, components, units.*, meta.*", "주날개 스팬 방향 내부하중(Fz 전단, Mx 굽힘, My 비틀림). fsm = 공력 + 관성 합산. "
                                                                                   "연속 난류(spanload_turbulence)는 포락선이 ± Ā U_σ 설계 증분"],
        ["", "table stations / envelope / frames", "절단 위치(y, x_ref), 단면별 최대·최소 포락선, 시간별 분포"],
        ["curves_&lt;이름&gt;.txt (curves)", "xlabel, ylabel, logy, meta.*, curves", "포락선, PSD, LCO 진폭-속도, 안정여유 곡선 등의 축 정보"],
        ["", "table curves", "x와 각 곡선의 값"],
        ["tsd_steady.txt (tsd_steady)", "mach, cp_star, converged, residuals, ny, nx", "TSD 정상 해의 조건, 음속 Cp*, 수렴 이력"],
        ["", "table grid", "j, i, y, x, cp: 윗면 Cp 분포"],
        ["vlm_steady.txt (vlm_steady)", "alpha_deg, CL, CDi, Cm, CL_alpha, span_efficiency, x_ac", "정상 VLM 극곡선과 양력 기울기, 스팬 효율, 공기역학 중심"],
        ["", "y_strip, cl_c, cl_local", "스팬 하중(스트립 y, 국소 cl c / c_ref, 국소 cl)"],
        ["uvlm_wake.txt (uvlm_wake)", "shape, surfaceN, free_wake", "UVLM 최종 후류 절점 좌표와 자유후류 여부"],
    ], [38 * mm, 54 * mm, 78 * mm], font=7.0, caption="결과 파일별 키", keep=False)
    fmt_md = (ROOT / "docs" / "OUTPUT_FORMAT.md").read_text(encoding="utf-8")

    def md_table(text, head, nth=0):          # two-column tables whose 2nd cell may hold `|` inside code spans
        i = text.find(head)
        rows = []
        for ln in text[i:].splitlines()[1:] if i >= 0 else []:
            if ln.startswith("#"):
                break
            if not ln.strip().startswith("|"):
                if rows:
                    break
                continue
            if set(ln.replace("|", "").strip()) <= set("-: "):
                continue
            c0, _, c1 = ln.strip()[1:].rstrip("|").partition(" | ")
            rows.append([mdinline(c0.strip()), mdinline(c1.strip())])
        return rows or None
    t = md_table(fmt_md, "## Route summaries", 0)
    if t:
        s += H3("results.txt의 summary 키 (경로, mode별)")
        s.append(P("아래 두 표는 docs/OUTPUT_FORMAT.md에서 그대로 가져온다(키 이름과 설명은 원문 영문)."))
        s += table([["경로 / mode", "summary 키"]] + t[1:], [40 * mm, 130 * mm], font=6.8,
                   caption="summary 키 (docs/OUTPUT_FORMAT.md)", keep=False)
    t = md_table(fmt_md, "### Files written by the freeplay", 0)
    if t:
        s += H3("freeplay, ase, uvlm, aero, trim control, whirl 경로가 쓰는 파일")
        s += table([["경로 / mode", "파일"]] + t[1:], [40 * mm, 130 * mm], font=6.8,
                   caption="경로별 추가 출력 파일 (docs/OUTPUT_FORMAT.md)", keep=False)
    s += H3("변형 애니메이션과 변형 형상 그림")
    s += table([
        ["파일", "경로", "내용"],
        ["anim_gust.gif", "gust discrete", "임계 돌풍 응답 동안의 공력 격자 변형(색 = 법선 변위), 돌풍 속도, 같은 순간의 스팬 굽힘 Mx"],
        ["anim_turbulence.gif", "gust continuous", "무작위 von Kármán 난류 한 실현(σ = U_σ)에서 뿌리 Mx 최대 구간의 변형, "
                                                   "뿌리 Mx, ± Ā U_σ 설계 하중 띠와 스팬 Mx"],
        ["anim_maneuver.gif", "maneuver", "탄성 변형과 조종면 변위, n_z, 스팬 Mx"],
        ["anim_flutter_mode_&lt;방법&gt;.gif", "flutter(PK, p; DLM, TSD, Mach-box, ZONA6), tsd flutter, uvlm flutter",
         "첫 플러터점의 모드형상 한 주기, 참여 모드의 진폭과 위상"],
        ["anim_flutter_mode_open / closed.gif", "ase flutter_suppression", "개루프, 폐루프 임계 고유벡터(2차원 단면: 플런지, 피치, 플랩). "
                                                                      "발산 근은 정적 형상을 진동시켜 표시"],
        ["anim_lco.gif", "freeplay", "LCO 마지막 주기: Goland 플랩 3차원 격자 또는 2차원 단면(익형, 플랩, 플런지)"],
        ["anim_gla.gif", "ase gla", "폐루프 변형(플랩 포함), 뿌리 Mx, 스팬 Mx"],
        ["trim_deformed.png, divergence_mode.png", "trim", "트림 탄성 형상(색 = ΔCp)과 스팬 Mx, 정적 발산 모드형상"],
        ["anim_whirl.gif", "whirl", "임계 whirl 모드 한 주기 동안 로터 축 끝의 궤적(전진 / 후진 whirl)"],
    ], [42 * mm, 34 * mm, 94 * mm], font=7.2, caption="animation true(기본값)일 때 쓰는 그림. 강체 좌표는 빼고 탄성 변형만 확대해 표시")
    return s



def sec_arch(R):
    s = []
    s += H2("2.2 모듈 구성과 해석 흐름")
    s += figure(fig_architecture(), "FLAAP 해석 흐름. 모든 해석은 동일한 모달 모델과 GAF 표 Q(k)를 공유한다.")
    s += table([
        ["패키지 / 모듈", "역할"],
        ["flaap.structures", "beam, plate(MITC4), shell(quad4/tri3), solid(tet4/tet10), modal, spline"],
        ["flaap.io", "legacy 입력덱, Nastran .f06, ANSYS 모달, OpenRadioss 입력덱, Radioss /EIG 결과(anim_to_vtk), CalculiX .frd/.dat 판독, TXT 결과 입출력"],
        ["flaap.geometry / aero", "양력면 격자, VLM, DLM, ZONA6, GAF, Roger/최소상태 RFA, 띠이론, TSD, UVLM, 초음속(피스톤/Mach box/zona7), M = 1(sonic)"],
        ["flaap.flutter", "K / PK / p 방법과 플러터·발산 식별, legacy 출력"],
        ["flaap.timedomain, gust, maneuver, loads", "상태공간, 돌풍, 기동, 단면하중(FSM/MDM)"],
        ["flaap.trim", "정적 트림, 발산, 조종 효율/역전"],
        ["flaap.nonlinear, flaap.ase", "조종면 freeplay LCO, 공력-서보-탄성"],
        ["flaap.aero.zona6", "날개-동체 패널법: DLM 날개 + 3-D 소스 패널 동체, 간섭 GAF"],
        ["flaap.whirl", "강체 로터 + 탄성 파일런 whirl flutter (준정상 날개요소, 자이로 연성)"],
        ["flaap.launcher", "평문 설정 파서, 사전검증 진단, 라우트 실행, 결과 계약"],
        ["studio/", "FLAAP Studio: 브라우저 기반 CAD형 모델러와 결과 뷰어"],
    ], [52 * mm, 118 * mm], caption="주요 모듈")
    s += H2("2.3 입력: 평문 설정 파일")
    s.append(P(
        "AI-CAE4ALL 형식을 따라 한 줄에 <font face='Consolas'>key value</font> 하나를 쓴다. "
        "<font face='Consolas'>model</font>은 해석 경로(modal, aero, flutter, gust, trim, maneuver, tsd, uvlm, freeplay, "
        "ase, whirl), <font face='Consolas'>mode</font>는 경로 내 연산을 고른다. % 는 주석 줄, # 은 행내 주석이며 쉼표로 "
        "목록을 쓴다. 양력면·조종면·하중 단면은 <font face='Consolas'>surfaceN / controlN / stationN</font> 인덱스 "
        "키로 정의한다."))
    s.append(code("""
% Goland wing flutter, DLM + PK (sea level)
model        flutter
mode         pk
structure    goland              # or plate / nastran / ansys / openradioss / stl / legacy
nmodes       4
mach         0.0
kmax         2.0
nk           20
density      1.225
velocities   60, 260, 101        # start, stop, count [m/s]
surface1     wing, 0,0,0, 0.5, 0.35,1.0,0, 0.3, 10, 14     # (custom planform)
control1     aileron, wing, 0.75, 0.55, 0.95              # hinge 75 % c, 55-95 % span
"""))
    s.append(P(
        "실행 전 사전검증이 파일 인코딩(BOM), 중복 키, 미지 키(철자 제안 포함), 형식, 값 범위, 파일 존재, "
        "경로별 필수 키, 상호 충돌(예: density와 altitude 동시 지정), TSD 적용 범위 등을 검사하고, "
        "CFG-xxx-nnn 코드와 수정 힌트를 출력한다. 오류가 있으면 해석을 시작하지 않는다(종료코드 1)."))
    s.append(code("""
python FLAAP_main.py --config configs/flutter/ex1/config_goland_pk.txt
python FLAAP_main.py --config <cfg> --check | --dry-run | --explain-config [--strict]
python FLAAP_main.py --list-models | --describe flutter | --audit-configs configs
python studio/start_studio.py          # GUI (http://127.0.0.1:8765)
"""))
    s += sec_input_keys()
    s += H2("2.5 출력 계약")
    s.append(P(
        "각 실행은 하나의 출력 폴더를 만든다. 결과는 입력 설정과 같은 문법(한 줄에 key value, % 주석)의 "
        "사람이 읽을 수 있는 텍스트 파일이다. results.txt(상태, 요약, 산출물 목록), config_resolved.txt(기본값 "
        "포함 전체 설정), modes.txt(진동수·모드형상·공력 격자 변위), aero_mesh.txt, cp.txt(k별·모드별 ΔCp), "
        "flutter_&lt;pk|k|p&gt;.txt(V-g/V-f), timehist_*.txt(시간응답), curves_*.txt(포락선·PSD 등), "
        "tsd_steady.txt 및 figures/*.png이다. 중첩 값은 점(.)으로 이은 키(summary.flutter_pk.velocity)로, "
        "배열은 'table 이름 ... end' 블록(첫 줄 열 이름, 이후 공백 구분 행)으로 쓴다. 누락 값은 none / nan이다. "
        "GUI, 테스트, 본 백서는 모두 같은 파서(flaap.io.results_txt.read_result)로 이 파일만 읽어 그림을 만든다. "
        "기존 JSON이 필요하면 설정에 output_json true를 추가한다."))
    s.append(code("""
kind          results
model         flutter
status        ok
summary.flutter_pk.velocity     153.29
summary.flutter_pk.frequency_hz 11.27

table branch.1                  % flutter_pk.txt: V-g / V-f of branch 1
        V          g   freq_hz         k
       60  -0.01523     7.712   0.2563
      ...
end
"""))
    s += sec_output_keys()
    s += sec_gui()
    return s


def gui_walk_rows():
    """docs/gui_walkthrough/<case>/<walk>/steps.json -> one record per walk (model, mode, variant, steps, js errors)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("gui_cases", ROOT / "tools" / "gui_cases" / "cases.py")
    cases = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cases)
    out = []
    for sj in sorted((ROOT / "docs" / "gui_walkthrough").glob("*/*/steps.json")):
        d = json.loads(sj.read_text(encoding="utf-8"))
        slug = d.get("slug", "")
        steps = d.get("steps", [])
        job = next((st["title"] for st in steps if "Job:" in st.get("title", "")), "")
        m = _re.search(r"Job:\s*(\w+)\s*/\s*(\w+)", job)
        if not m:
            continue
        model, mode = m.group(1), m.group(2)
        variant = ""
        w = cases.WALKS.get(slug)
        if w and (ROOT / w["cfg"]).exists():
            kv = dict(ln.split(None, 1) for ln in (ROOT / w["cfg"]).read_text(encoding="utf-8", errors="ignore").splitlines()
                      if ln.strip() and not ln.lstrip().startswith("%") and len(ln.split(None, 1)) == 2)
            am = kv.get("aero_method", "").split("#")[0].strip()
            if am and am not in ("dlm", "auto"):
                variant = am
        st = _re.search(r"^status\s+(\S+)", d.get("summary", ""), _re.M)
        out.append(dict(slug=slug, model=model, mode=mode, variant=variant, nsteps=len(steps),
                        js=len(d.get("errors", [])), status=st.group(1) if st else "?", in_cases=w is not None))
    return out


def sec_gui():
    s = []
    s += H2("2.7 FLAAP Studio (GUI)와 메쏘드별 GUI 검증")
    s.append(P(
        "FLAAP Studio는 표준 라이브러리 HTTP 서버와 의존성 없는 JavaScript로 구현된 로컬 GUI이다. 평면도 위에서 "
        "양력면과 조종면을 CAD처럼 그리고(격자 스냅, 핸들 편집, 수치 속성창), 설정 파일과 양방향으로 변환하며, "
        "사전검증과 실행 로그를 확인하고, 결과를 3-D 모드 애니메이션, ΔCp 분포, V-g/V-f, 시간응답 그래프로 본다. "
        "Job 페이지는 '무엇을 계산하는가'(작업 카드)를 먼저 고르고 그 안에서 방법(model / mode)을 고르게 되어 있다."))
    rows = gui_walk_rows()
    try:
        from flaap.launcher import specs as _specs
        all_pairs = [(r, m) for r, rs in _specs.ROUTES.items() for m in rs.modes]
    except Exception:                                   # noqa: BLE001
        all_pairs = []
    if rows:
        s.append(P(
            "각 해석 방법이 GUI에서 필요한 입력을 모두 받는지, 불필요한 입력을 요구하지 않는지 확인하려고 검증 케이스의 "
            "설정을 Studio에서 처음부터 다시 만들었다(tools/gui_cases, Playwright로 Studio를 조작). 각 워크스루는 New case에서 "
            "시작해 작업·방법 선택, 구조, 공력 형상, 조건 입력, 사전검증, 실행, 결과 화면까지 단계마다 화면을 저장하고, "
            "끝에 GUI가 만든 설정을 배포 config와 키 단위로 비교한다(compare_cfg.py, 경로·제목 제외). "
            "아래 표는 docs/gui_walkthrough/*/steps.json을 방법별로 모은 것이다."))
        agg = {}
        for r in rows:
            k = (r["model"], r["mode"] + (f" ({r['variant']})" if r["variant"] else ""))
            a = agg.setdefault(k, dict(n=0, steps=0, js=0, ok=0, cases=set()))
            a["n"] += 1
            a["steps"] += r["nsteps"]
            a["js"] += r["js"]
            a["ok"] += r["status"] == "ok"
            a["cases"].add(r["slug"].split("/")[0])
        order = {p: i for i, p in enumerate(all_pairs)}
        keys = sorted(agg, key=lambda k: (order.get((k[0], k[1].split(" ")[0]), 999), k[1]))
        t = [["경로", "mode", "워크스루", "단계", "실행 ok", "JS 오류", "검증 케이스"]]
        for k in keys:
            a = agg[k]
            t.append([k[0], k[1], str(a["n"]), str(a["steps"]), f"{a['ok']}/{a['n']}", str(a["js"]),
                      ", ".join(sorted(a["cases"]))])
        n_walk = len(rows)
        n_ok = sum(r["status"] == "ok" for r in rows)
        n_js = sum(r["js"] for r in rows)
        s += table(t, [18 * mm, 30 * mm, 15 * mm, 12 * mm, 15 * mm, 13 * mm, 67 * mm], font=7,
                   caption=f"메쏘드별 GUI 워크스루 ({n_walk}개, 실행 ok {n_ok}, JS 오류 합계 {n_js})", keep=False)
        covered = {(r["model"], r["mode"]) for r in rows}
        missing = [f"{r} / {m}" for r, m in all_pairs if (r, m) not in covered]
        txt = (f"전체 {len(all_pairs)}개 (경로, mode) 가운데 {len(all_pairs) - len(missing)}개를 GUI로 직접 실행했다. ")
        if missing:
            via = {"flutter / pk": "", "flutter / k": "flutter / all 워크스루가 K 해를 함께 계산",
                   "flutter / p": "flutter / all 워크스루가 p 해를 함께 계산"}
            parts = [m + (f" ({via[m]})" if via.get(m) else "") for m in missing]
            txt += "GUI 워크스루가 없는 방법: " + ", ".join(parts) + ". "
        txt += ("워크스루 중 발견한 GUI 결함(내장 plant 선택 불가, 구조 없는 공력 작업의 오류, 템플릿 기본값 누출, 조건 입력 전 "
                "미리보기 실패, ZONA6 동체 bodyN 입력란 없음 등)은 Studio 쪽에서 고쳤고 그 목록과 단계별 화면은 docs/gui_walkthrough/README.md에 있다.")
        s.append(P(txt))
    shots = sorted((ROOT / "studio" / "screenshots").glob("*.png")) if (ROOT / "studio" / "screenshots").exists() else []
    cap = {"01": "모델러: 평면도 위 양력면/조종면 그리기와 속성 편집", "02": "플러터 결과 V-g / V-f",
           "03": "Goland 날개 3-D 모드형상 애니메이션", "04": "진동 압력분포 ΔCp", "05": "돌풍 시간응답",
           "06": "돌풍 포락선/PSD 곡선", "07": "TSD 정상해 Cp 분포", "13": "Nastran .f06 모드형상",
           "14": "기동 시간응답"}
    for sp in shots:
        if sp.stem[:2] in cap:
            s += figure(sp, f"FLAAP Studio - {cap[sp.stem[:2]]}", max_h=85 * mm)
    return s


def sec_theory_structure():
    s = []
    s += H1("3. 이론")
    s += H2("3.1 구조 동역학과 모달 축약")
    s.append(P("FE 이산화된 구조의 비감쇠 자유진동은 일반화 고유치 문제로 귀결되며, 하위 n개 모드로 변위를 "
               "근사하면 모달 운동방정식을 얻는다."))
    s.append(eq(r"\mathbf{K}\,\phi_i=\omega_i^2\,\mathbf{M}\,\phi_i,\qquad \mathbf{u}(t)\approx\mathbf{\Phi}\,\eta(t)"))
    s.append(eq(r"\mathbf{M}_{hh}\ddot\eta+\mathbf{C}_{hh}\dot\eta+\mathbf{K}_{hh}\eta=q_\infty\,\mathbf{Q}(k)\,\eta+\mathbf{f}_{ext},"
                r"\qquad \mathbf{M}_{hh}=\mathbf{\Phi}^T\mathbf{M}\mathbf{\Phi},\ \ \mathbf{K}_{hh}=\mathbf{\Phi}^T\mathbf{K}\mathbf{\Phi}"))
    s.append(P("모달 감쇠는 C<sub>hh</sub> = diag(2ζ<sub>i</sub> ω<sub>i</sub> m<sub>i</sub>)로 둔다. FLAAP은 다음 요소로 "
               "구조 모델을 직접 만들거나 외부 모달 결과를 읽는다."))
    s += table([
        ["요소 / 소스", "정식화", "용도"],
        ["보 (Goland)", "Hermite 3차 굽힘 + 선형 St-Venant 비틀림, 질량중심 편심 관성 결합", "막대형 날개, 해석해 검증"],
        ["MITC4 판", "Reissner-Mindlin, 혼합보간 전단(Bathe-Dvorkin)으로 잠김 제거, 직교이방성", "AGARD 445.6, 사다리꼴 판"],
        ["평판 쉘 quad4 / tri3", "MITC4 굽힘 + 막 + drilling, 요소 국부좌표 → 전역 6자유도 변환", "STL 중립면 쉘 모델"],
        ["고체 tet4 / tet10", "등매개 사면체, 일관 질량", "덩어리형 부품, STEP 고체"],
        ["Nastran / ANSYS / CalculiX", ".f06 SOL 103 고유벡터, ANSYS 모달 출력, CalculiX .frd 판독. Nastran 벌크 덱은 직접 풀며, ASET / OMIT 카드로 모드를 축약(Guyan)할 수 있음", "상용·오픈소스 FE 모달 연동"],
        ["OpenRadioss", "입력덱(/NODE, /SHELL, /BRICK, /TETRA, 물성)으로 FE 재구성 후 고유치 해석", "충돌해석 모델 재사용"],
        ["Radioss /EIG 결과", "anim_to_vtk 변환 VTK(Displacement, Rotational_DOF)의 모드형상 + 진동수(TIME 또는 엔진 리스팅), 선택적으로 입력덱 질량행렬로 일반화 질량 계산", "상용 Radioss 고유치 해석 결과 직접 사용"],
        ["STL / STEP", "gmsh 격자 → 쉘(두께 지정) 또는 tet10 → 고유치 해석", "형상 + 물성 → 모달"],
    ], [34 * mm, 90 * mm, 46 * mm], caption="구조 모델 소스")
    s += H2("3.2 구조-공력 연성 (스플라인)")
    s.append(P("구조 절점 변위를 공력 격자의 힘점(1/4 코드)과 콜로케이션점(3/4 코드)으로 보간한다. 기본은 "
               "무한판 스플라인(IPS, Harder &amp; Desmarais 1972)으로, 무한 판의 처짐 해를 기저로 쓴다."))
    s.append(eq(r"w(x,y)=a_0+a_1x+a_2y+\sum_{i=1}^{N}F_i\,r_i^2\ln r_i^2,\qquad r_i^2=(x-x_i)^2+(y-y_i)^2"))
    s.append(P("기울기 ∂w/∂x는 해석적으로 미분해 수직세(normalwash)에 쓴다. 이 밖에 TPS/다중이차 RBF(원본 "
               "Thin_plate_spline.f90 대체), 막대 모델용 보 스플라인(굽힘+비틀림 강체 단면 가정), 원본의 "
               "역거리 4-corner 보간(legacy)을 제공한다. 공력 격자 변위는 결과 파일(modes.txt의 aero_h 표)로도 "
               "출력되어 GUI 3-D 모드 표시에 쓰인다."))
    return s


def sec_theory_aero():
    s = []
    s += H2("3.3 이중격자법 (DLM)")
    s.append(P("양력면을 사다리꼴 상자로 나누고, 각 상자의 1/4 코드선에 압력 이중항(doublet) 선을, 3/4 코드 "
               "중앙에 콜로케이션점을 둔다(Albano &amp; Rodden 1969). 콜로케이션점의 수직세와 상자 압력차 ΔCp는 "
               "공력 영향계수 행렬 D로 연결된다."))
    s.append(eq(r"\frac{w_r}{V}=\sum_s D_{rs}(k,M)\,\Delta C_{p,s},\qquad \mathbf{D}=\mathbf{D}_0+\mathbf{D}_1(k)"))
    s.append(P("정상 부분 D<sub>0</sub>는 말굽와류 VLM으로(압축성은 Prandtl-Glauert 신장), 진동 증분 D<sub>1</sub>은 "
               "Landahl(1967) 커널을 Laschka 11항 지수근사와 Rodden-Taylor-McIntosh(1998)의 스팬방향 4차 근사로 적분한다."))
    s.append(eq(r"D_{1,rs}=\frac{\Delta x_s}{8\pi}\int_{-e}^{e}\left[\frac{P_1}{r_1^2}+\frac{P_2}{r_1^4}\right]d\eta,"
                r"\qquad P_j=\left(K_j\,e^{-i\omega x_0/V}-K_{j0}\right)T_j"))
    s.append(P("모드 j의 수직세와 일반화 공기력(GAF)은 다음과 같다. h는 공력 격자에서의 모드 수직변위이다."))
    s.append(eq(r"\frac{w_j}{V}=\frac{\partial h_j}{\partial x}+\frac{ik}{b}h_j,\qquad "
                r"\Delta\mathbf{C}_p=\mathbf{D}^{-1}\mathbf{W},\qquad \mathbf{Q}(k)=\mathbf{H}_f^{T}\,\mathrm{diag}(A)\,\Delta\mathbf{C}_p"))
    s.append(P("수직 돌풍 w<sub>g</sub> e<super>iω(t-(x-x<sub>0</sub>)/V)</super>에 대해서는 침투 지연을 포함한 수직세 열 "
               "-cos γ e<super>-ik(x-x<sub>0</sub>)/b</super>로 돌풍 GAF 열 Q<sub>g</sub>를, 조종면은 힌지선 회전에 따른 "
               "강체 회전 모드를 추가해 Q<sub>δ</sub>를 얻는다. 대칭/반대칭 조건은 y=0 거울상 상자로 처리한다."))
    s.append(P("<b>띠이론 (Theodorsen).</b> 3-D 효과를 무시한 2-D 극한으로, 각 스팬 위치의 단면에 비정상 판 이론을 적용한다. "
               "플런지 h와 피치 α(탄성축 기준)에 대한 단위 스팬당 양력과 모멘트는 Theodorsen 함수 C(k)로 표현되며, "
               "FLAAP은 이를 같은 모달 GAF 표 형식으로 만들어 PK 해석에 넣는다. Sears 함수는 돌풍 열에 쓴다."))
    s.append(eq(r"C(k)=\frac{H_1^{(2)}(k)}{H_1^{(2)}(k)+iH_0^{(2)}(k)}"))
    s.append(eq(r"L'=\pi\rho b^2\left(\ddot h+V\dot\alpha-ba\ddot\alpha\right)+2\pi\rho Vb\,C(k)\left[\dot h+V\alpha+b\left(\frac{1}{2}-a\right)\dot\alpha\right]"))
    s += H2("3.4 천음속 미소교란 (TSD)")
    s.append(P("DLM은 선형 이론이므로 M ≈ 0.9-1.0에서 충격파와 두께 효과가 만드는 '천음속 dip'을 예측하지 못한다. "
               "FLAAP의 TSD 솔버는 CAP-TSD/XTRAN3S 계열의 3-D 주파수영역 시간선형화 정식화를 따른다. 정상 "
               "평균유동은 보존형 비선형 TSD 방정식을 Murman 형 형식 전환 차분(완전 보존 충격점 연산자)과 "
               "뉴턴 반복으로 푼다."))
    s.append(eq(r"\frac{\partial}{\partial x}\left[(1-M^2)\phi_x-\frac{\gamma+1}{2}M^2\phi_x^2\right]+\phi_{yy}+\phi_{zz}=0,"
                r"\qquad C_p=-2\phi_x"))
    s.append(P("비정상 섭동 φ = φ<sub>0</sub> + φ<sub>1</sub> e<super>i κ t</super>는 평균유동에 대해 선형화된다(κ는 아래 식의 무차원 진동수). "
               "계수 A가 국소 Mach 수 정보를 담아, 초음속 영역과 충격파 위치가 진동 압력에 반영된다."))
    s.append(eq(r"\frac{\partial}{\partial x}\left[A\,\phi_{1,x}\right]+\phi_{1,yy}+\phi_{1,zz}+M^2\kappa^2\phi_1-2i\kappa M^2\phi_{1,x}=0,"
                r"\quad A=1-M^2-(\gamma+1)M^2\phi_{0,x}"))
    s.append(P("φ<sub>0</sub> = 0이면 정확한 선형 압축성 포텐셜 방정식이 되므로 두께 0, 아음속에서 DLM과 일치해야 하며 "
               "이를 단위시험으로 확인한다. 날개면에는 Neumann 조건 φ<sub>1,z</sub> = w/V, 후류에는 순환의 대류 조건, "
               "원방에는 복소 좌표 신장 PML(Berenger 1994)을 둔다. 결과 ΔCp를 같은 스플라인으로 적분해 "
               "TSD 기반 Q(k)를 만들면 이후의 모든 해석(플러터, 돌풍)이 그대로 동작한다."))
    s.append(P("<b>양력 TSD 평균유동 (받음각, 캠버).</b> 대칭 두께 문제는 z → -z 대칭이라 윗면 해만 풀면 된다. 받음각 α와 캠버 "
               "z<sub>c</sub>(x, y)가 있으면 이 대칭이 깨지므로 윗면 포텐셜 U(x, y, z)와 거울상 아랫면 포텐셜 L(x, y, ζ) = φ(x, y, -ζ)를 "
               "같은 반공간 격자에 두고, 각자 자기 계수 A와 형식 전환 스위치를 가진 TSD 방정식을 푼다. 두 장은 z = 0 평면에서만 결합된다. "
               "날개면에서는 얇은 날개 경계조건(윗면/아랫면 기울기)을, 날개 밖 상류·측면에서는 연속(U = L)과 법선 유속 연속을, "
               "후류에서는 법선 유속 연속과 뒷전 순환 U - L의 대류를 둔다."))
    s.append(eq(r"U_z=\frac{t'}{2}+z_c'-\alpha,\quad L_\zeta=\frac{t'}{2}-z_c'+\alpha\ \ (\mathrm{wing}),\qquad "
                r"(U-L)(x)=(U-L)_{TE}\,e^{-i\kappa(x-x_{TE})}\ \ (\mathrm{wake})"))
    s.append(P("압력은 Cp<sub>u</sub> = -2U<sub>x</sub>, Cp<sub>l</sub> = -2L<sub>x</sub>이고 압력차는 ΔCp = 2(U - L)<sub>x</sub>"
               "(비정상에서는 2[(U<sub>1</sub> - L<sub>1</sub>)<sub>x</sub> + i κ (U<sub>1</sub> - L<sub>1</sub>)])이다. "
               "(U - L)/2가 대칭 솔버의 포텐셜 역할을 하므로 GAF, ΔCp, 뒷전 포텐셜 계산을 그대로 재사용한다. "
               "α = 0이고 캠버가 없으면 대칭 솔버와 기계 정밀도(10<super>-15</super>)로 일치해야 하며, 받음각에 따라 윗면 충격파는 뒤로 "
               "이동하고 약한 아랫면 충격파는 사라진다. 이 평균유동에 대해 선형화하면 받음각이 있는 천음속 플러터를 구할 수 있다."))
    s.append(P("<b>둥근 앞전과 후퇴 날개 (tsd_le_refine, tsd_coefficients).</b> 받음각이 있는 둥근 앞전에는 좁은 흡입 봉우리가 생기는데, "
               "같은 크기의 시위 방향 격자는 이를 놓친다. tsd_le_refine 4는 점의 수를 그대로 두고 앞전의 첫 칸을 평균의 1/4로 줄이며, "
               "이후 칸은 15 %씩 커진다. 후퇴 날개의 비스듬한 충격파에는 Ames 또는 NLR 계수에 들어 있는 후퇴 흐름 항"
               "(φ<sub>y</sub><super>2</super>, φ<sub>x</sub>φ<sub>y</sub>)도 필요하다. ONERA M6 날개(M 0.8395, α 3.06도)의 윗면 "
               "압력을 AGARD-AR-138 실험과 비교하면, 스팬 20 ~ 95 % 여섯 단면의 평균 |ΔCp|가 고전 식과 균일 격자(시위 32점)의 "
               "0.14 ~ 0.23에서 두 설정(시위 48점)으로 0.05 ~ 0.07로 줄었다. 스팬 99 % 단면은 0.16으로 여전히 크게 다르다. "
               "기본값은 둘 다 끈 상태이고, 받음각 2도 이상이면 사전 점검이 알려 준다."))
    s.append(P("<b>정적 변형을 반영한 평균유동 (tsd_static_q).</b> 날개는 자기 양력으로 휘고 비틀리며, 천음속에서는 이 변화가 충격파 위치를 "
               "옮긴다. 동압 q에서 모달 변위 η의 정적 평형을 비선형 TSD 공력 F(η)와 함께 Newton 반복으로 풀고, 그 형상의 평균유동에 대해 "
               "비정상 유동을 선형화한다. Q<sub>0</sub>는 k = 0의 시간선형화 일반화 공력이다. 고정 지지 모드만 쓰며 자중은 넣지 않는다. "
               "정적 발산 동압 이상이면 안정한 형상이 없으므로 계산을 멈추고 발산 동압을 알린다."))
    s.append(eq(r"K\eta=q\,F(\eta),\qquad\left(\frac{K}{q}-Q_0\right)\Delta\eta=F(\eta)-\frac{K\eta}{q}"))
    s.append(P("<b>여러 양력면의 TSD 보정 (tsd_increment).</b> TSD 솔버는 반날개 하나를 풀지만, 패널법 모델에서 고른 면마다 두께가 있는 "
               "해와 없는 해의 차이를 더하면 꼬리날개나 동체가 있는 모델에도 쓸 수 있다. 상반각이 있는 날개, 수직꼬리, 왼쪽 날개는 그 면의 "
               "평면으로 좌표를 돌려서 푼다. x와 시위, 후퇴각, 스팬은 실제 길이 그대로이다. 면의 평균 받음각은 전기체의 받음각 α와 옆미끄럼각 β"
               "(오른쪽에서 오는 바람이 양)를 면의 윗면 법선 u 방향으로 투영한 값이다."))
    s.append(eq(r"\alpha_{s}=\alpha\,u_z-\beta\,u_y"))
    s.append(P("tsd_interaction을 켜면 보정한 면의 압력을 다른 면, 동체와 함께 푼다. A는 패널법의 영향계수 행렬, x는 압력차와 동체 소스, "
               "w는 운동이 주는 내리흐름, d<sub>i</sub>는 면 i의 압력 증분, J<sub>i</sub>는 유도 내리흐름에 대한 두 TSD 응답의 차이, "
               "E<sub>i</sub>는 나머지 면과 동체가 면 i에 주는 영향계수, W<sub>i</sub>는 면 i가 자기 뿌리에 대해 대칭일 때의 영향계수이다. TSD 해는 뿌리에 평평한 벽을 두고 풀므로, 실제 주위와 그 벽의 "
               "차이 A<sub>ii</sub> - W<sub>i</sub>는 외부 영향으로 들어간다. 정상 평균유동은 면마다 따로 풀며, 면 사이의 정상 간섭은 없다."))
    s.append(eq(r"A\,x=w+\sum_i W_i\,d_i,\qquad d_i=d_i^{motion}-J_i\left[E_i\,x_{\sim i}+(A_{ii}-W_i)\,x_i\right]"))
    return s


def sec_theory_flutter():
    s = []
    s += H2("3.5 플러터 해석: K, PK, p 방법")
    s.append(P("<b>K 방법(V-g).</b> 조화 운동을 가정하고 인공 구조감쇠 g를 도입하여 k마다 복소 고유치를 푼다. "
               "g가 0을 지나 양이 되는 점이 플러터이다."))
    s.append(eq(r"\left[\mathbf{K}(1+ig)-\omega^2\left(\mathbf{M}+\frac{\rho b^2}{2k^2}\mathbf{Q}(k)\right)\right]\eta=0"))
    s.append(P("<b>PK 방법.</b> 속도마다 각 가지(branch)에 대해 k를 반복 갱신하여 공기력의 실수부를 강성으로, "
               "허수부를 감쇠로 넣은 고유치 문제를 맞춘다(British/Nastran PK). 감쇠 g = 2γ가 물리적 의미를 가진다."))
    s.append(eq(r"\left[\mathbf{M}p^2+\left(\mathbf{C}-\frac{\rho bV}{2k}\mathbf{Q}^I\right)p+\left(\mathbf{K}-q\,\mathbf{Q}^R\right)\right]\eta=0,"
                r"\qquad p=\omega(\gamma+i)"))
    s.append(P("<b>p 방법.</b> 아래의 Roger RFA로 만든 상태공간 행렬 A(V)의 고유치를 직접 구한다. 반복이 없고 임의 감쇠에서도 "
               "정확하며, 시간영역 모델과 같은 행렬을 쓴다. 세 방법 모두 모드 추적(고유벡터 상관 + 진동수 연속성)과 "
               "g의 부호 변화 보간으로 플러터(ω &gt; 0)와 발산(ω → 0)을 자동 식별하고, 원본 형식의 "
               "Vg_save.dat / Vf_save.dat도 출력한다."))
    s += H2("3.6 유리함수 근사(RFA)와 상태공간 모델")
    s.append(P("표로 주어진 Q(ik)를 Laplace 영역으로 확장하기 위해 Roger(1977) 근사를 최소자승으로 맞춘다. "
               "지연근 β<sub>l</sub>은 원본 기본값 1.7 k<sub>max</sub>(l/(n<sub>lag</sub>+1))<super>2</super>이다. "
               "k = 0 정확 일치 구속, Karpel 최소상태 근사도 제공한다."))
    s.append(eq(r"\mathbf{Q}(s')\approx\mathbf{A}_0+\mathbf{A}_1 s'+\mathbf{A}_2 s'^2+\sum_{l=1}^{n_{lag}}\mathbf{A}_{l+2}\frac{s'}{s'+\beta_l},"
                r"\qquad s'=\frac{sb}{V}"))
    s.append(P("지연 상태 y<sub>l</sub> = s′/(s′+β<sub>l</sub>) ξ 를 도입하면 1차 상태방정식이 된다. 입력은 돌풍 "
               "w<sub>g</sub>, ẇ<sub>g</sub>와 조종면 각도 δ 및 그 1차·2차 시간미분이며, 단면 하중과 상자 압력도 같은 상태의 선형 출력이다."))
    s.append(eq(r"\dot{\mathbf{x}}=\mathbf{A}(V)\mathbf{x}+\mathbf{B}\mathbf{u},\quad \mathbf{x}=[\eta,\dot\eta,y_1..y_L,z_1..z_L],"
                r"\quad \dot y_l=\dot\xi-\frac{V}{b}\beta_l y_l"))
    return s


def sec_theory_loads():
    s = []
    s += H2("3.7 돌풍 하중")
    s.append(P("<b>이산 돌풍 (CS-25.341(a)).</b> 1-cos 형상의 수직 돌풍을 기준점에서 정의하고, 상자별 침투 지연은 Q<sub>g</sub>에 "
               "포함된다. 돌풍 길이 H = 9-107 m를 훑어 각 출력의 최대값 포락선과 임계 H를 구한다."))
    s.append(eq(r"w_g(s)=\frac{U_{ds}}{2}\left(1-\cos\frac{\pi s}{H}\right),\quad 0\leq s\leq 2H,\qquad "
                r"U_{ds}=U_{ref}\,F_g\left(\frac{H}{106.68}\right)^{1/6}"))
    s.append(P("<b>연속 난류 (CS-25.341(b)).</b> von Kármán 스펙트럼(L = 762 m)에 대해 주파수응답 H<sub>y</sub>(ω)로 "
               "응답 PSD를 구하고, 설계 하중 y<sub>1g</sub> ± U<sub>σ</sub> Ā와 영교차 수 N<sub>0</sub>를 계산한다."))
    s.append(eq(r"\Phi_w(\Omega)=\sigma^2\frac{L}{\pi}\frac{1+\frac{8}{3}(1.339L\Omega)^2}{\left[1+(1.339L\Omega)^2\right]^{11/6}},"
                r"\qquad \bar A=\frac{\sigma_y}{\sigma_w},\quad N_0=\frac{1}{2\pi}\frac{\sigma_{\dot y}}{\sigma_y}"))
    s.append(P("<b>두 가지 해법.</b> 시간영역 해법은 공력을 유리함수(RFA)로 근사한 상태공간을 적분한다. 주파수영역 해법"
               "(gust_method direct, turbulence_method direct)은 근사 없이 공력 표를 k에 대해 보간하여 모드 응답과 단면 하중을 구한다. "
               "돌풍이 x<sub>0</sub>에서 x까지 가는 동안 Q<sub>g</sub>에는 exp(-ik(x - x<sub>0</sub>)/b)의 위상이 곱해지므로, 길이 L인 기체의 "
               "k 간격은 Δk L/b가 약 1.5 rad 이하가 되도록 잡는다. 연속 난류의 기본값(auto)은 표의 k 사이에서 근사 오차가 5 %를 넘으면 "
               "주파수영역 해법을 고른다."))
    s += H2("3.8 정적 공탄성: 트림과 발산")
    s.append(P("k = 0의 GAF로 탄성·강체 모드와 트림 변수(받음각, 피치 각속도, 조종면 등) ξ를 연결한다. 자유 변수 수를 "
               "방정식 수와 같게 지정하여 푸는 Nastran SOL 144형 모달 정식화이다."))
    s.append(eq(r"\mathbf{K}\eta-q\,\mathbf{Q}_0\,\xi=-\mathbf{M}\,\mathbf{a},\qquad a_{plunge}=n_zg"))
    s.append(P("발산 동압은 det(K - q Q<sub>0,ee</sub>) = 0의 최소 양의 근이며, 조종 효율은 탄성/강체 조종미계수 비, "
               "역전 동압은 효율이 0이 되는 q로 구한다."))
    s += H2("3.9 기동 하중 (CS-25.331(c))")
    s.append(P("강체(플런지, 피치) 모드와 탄성 모드를 전체 FE 질량행렬로 결합하고 RFA 상태공간에 조종면을 처방 입력으로 "
               "넣는다. 받음각은 피치 모드 수직세 α = θ - ż/V로 생기며 단주기 운동이 자연히 포함된다. (c)(1) 급격 입력과 "
               "(c)(2) 체크 기동 δ(t) = δ<sub>1</sub> sin ωt (0 ≤ t ≤ 3π/2ω)을 구현하고, δ<sub>1</sub>은 한계 하중배수에 "
               "정확히 도달하도록 선형 스케일한다. 단면 하중은 힘 합산법(FSM: 공기력 + 관성력)과 모드 변위법(MDM)으로 복원한다."))
    s.append(eq(r"\mathbf{F}_{FSM}=q\,\Delta C_p A\,\mathbf{n}-\mathbf{M}_{fe}\mathbf{\Phi}\ddot\eta,\qquad "
                r"\mathbf{F}_{MDM}=\mathbf{K}_{fe}\mathbf{\Phi}\eta"))
    return s


def sec_theory_nonlinear_ase():
    s = []
    s += H2("3.10 조종면 freeplay와 한계주기진동(LCO)")
    s.append(P("조종면 힌지의 유격(freeplay) δ<sub>fp</sub>는 힌지 모멘트-회전 관계를 구간선형으로 만든다. 선형 플러터 "
               "속도 이하에서도 유한 진폭의 LCO가 생길 수 있어 CS-25.629와 AC 25.629-1B가 별도 평가를 요구한다."))
    s.append(eq(r"M_h=K_h\,f(\delta),\qquad f(\delta)=\delta-\delta_{fp}\ (\delta>\delta_{fp}),\quad 0\ "
                r"(|\delta|\leq\delta_{fp}),\quad \delta+\delta_{fp}\ (\delta<-\delta_{fp})"))
    s.append(P("<b>시간적분.</b> 조종면 회전을 자유도로 갖는 RFA 상태공간에 비선형 힌지 복원력을 피드백으로 넣고 "
               "적분하여 LCO 진폭과 진동수를 얻는다. <b>기술함수(describing function).</b> 진폭 A의 조화 운동에 대한 "
               "1차 고조파 등가 강성은 다음과 같으며, 등가 힌지 강성으로 선형 플러터 해석을 반복하면 진폭-속도 LCO "
               "곡선을 빠르게 얻는다. 두 방법의 일치가 검증 지표이다."))
    s.append(eq(r"\frac{K_{eq}(A)}{K_h}=1-\frac{2}{\pi}\left[\arcsin\frac{\delta_{fp}}{A}+\frac{\delta_{fp}}{A}\sqrt{1-\frac{\delta_{fp}^2}{A^2}}\right],\qquad A>\delta_{fp}"))
    s += H2("3.11 공력-서보-탄성 (ASE)")
    s.append(P("조종면 작동기를 2차 시스템으로, 센서(가속도/각속도)를 공탄성 상태의 선형 출력으로 두고 제어기 K(s)를 "
               "결합해 폐루프 상태공간을 만든다. 폐루프 고유치의 속도 추적으로 능동 플러터 억제(AFS) 효과를, "
               "돌풍 입력 응답으로 돌풍 하중 완화(GLA)를, 루프 전달함수의 Nyquist/Bode로 이득·위상 여유를 평가한다."))
    s.append(eq(r"\frac{\delta(s)}{\delta_c(s)}=\frac{\omega_a^2}{s^2+2\zeta_a\omega_as+\omega_a^2},\qquad "
                r"y=\mathbf{C}_s\mathbf{x},\qquad \delta_c=-K(s)\,y"))
    s.append(eq(r"\dot{\mathbf{x}}_{cl}=\mathbf{A}_{cl}(V,K)\,\mathbf{x}_{cl}+\mathbf{B}_{g}w_g,\qquad L(s)=K(s)\,G_{y\delta}(s)"))
    s.append(P("<b>제어기를 켠 하중.</b> 같은 폐루프로 절점 외력과 장착물 분리 응답(force), 하중별 최악 돌풍(matched_filter)을 구해 "
               "제어기가 없을 때와 비교한다. 장착물이 떨어지는 순간에는 기체 모드가 바뀌므로 변위와 속도, 공력 지연 상태, 제어기 상태를 "
               "이어서 적분한다. 작동기의 변위·속도 한계는 이 두 연산에 들어가지 않으며, 필요한 변위와 속도를 결과에 적어 한계와 비교할 수 있게 한다. "
               "제어기 이득이 0일 때 transient와 gust 결과로 돌아가는지로 확인했고, 외부 기준과는 비교하지 않았다."))
    return s


def sec_theory_vlm_supersonic():
    s = []
    s += H2("3.12 와류격자법 (VLM)과 비정상 와류격자법 (UVLM)")
    s.append(P("<b>정상 VLM.</b> 양력면을 패널로 나누고 1/4 코드에 말굽와류, 3/4 코드에 콜로케이션점을 둔다. "
               "비관통 조건으로 순환 Γ를 구하고, 쿠타-주코프스키 정리로 양력을, Trefftz 평면의 후류 수직세로 "
               "유도항력을 계산한다(압축성은 Prandtl-Glauert 신장)."))
    s.append(eq(r"\sum_s A_{rs}\Gamma_s=-\mathbf{V}_\infty\cdot\mathbf{n}_r,\qquad "
                r"L=\rho V_\infty\sum_s\Gamma_s\Delta y_s,\qquad D_i=-\frac{\rho}{2}\int_{-b/2}^{b/2}\Gamma(y)\,w_{T}(y)\,dy"))
    s.append(P("<b>비선형 UVLM.</b> Katz &amp; Plotkin(2001)의 와류고리 정식화를 따른다. 패널마다 와류고리 세기 Γ를 두고, "
               "매 시간 스텝 Δt = Δx/U마다 뒷전 고리가 후류로 방출된다(Kelvin 정리). 날개 운동(피치, 플런지)과 돌풍 "
               "수직세 w<sub>g</sub>(x - Ut)는 콜로케이션 조건에 들어가고, 후류는 고정(평판) 또는 자유(국소 유도속도로 "
               "대류, roll-up)로 둘 수 있다. 하중은 Simpson, Palacios &amp; Murua(2013)처럼 각 속박 와류 선분에 국소 속도"
               "(자유류 + 물체 운동 + 돌풍 + 유도속도)로 쿠타-주코프스키 정리를 적용하고 비정상 항 ρ(∂Γ/∂t)A n을 더해 구한다. "
               "비압축성(M = 0) 정식화이다."))
    s.append(eq(r"\sum_s A_{rs}\Gamma_s^{n}=-\left(\mathbf{V}_\infty+\mathbf{v}_{w}^{n}-\mathbf{v}_{b}^{n}+w_g\mathbf{e}_z\right)\cdot\mathbf{n}_r,"
                r"\qquad \mathbf{F}=\sum_{\mathrm{seg}}\rho\,\Gamma_{\mathrm{seg}}\,\mathbf{V}_{\mathrm{loc}}\times\mathbf{l}_{\mathrm{seg}}+\sum_s\rho\,\frac{\partial\Gamma_s}{\partial t}A_s\mathbf{n}_s"))
    s.append(P("양력은 자유류 수직 성분, 항력은 자유류 방향 성분이다(x 하류, z 위). 항력에는 유도항력과 앞전 흡입력의 "
               "비정상 효과가 포함되므로 조화 플런지에서 평균 추력(C<sub>T</sub> = -C<sub>D</sub>)이 나온다(Garrick 1936). "
               "결과는 CL, CD, CY, Cm, L, D, M<sub>y</sub>의 시간 이력과 스트립 양력 분포로 저장된다."))
    s.append(P("<b>선형 UVLM.</b> 평판 형상과 길이 UΔt의 고정 평판 후류 주위로 선형화하면(Murua, Palacios &amp; Graham 2012) "
               "이산시간 상태공간 모델이 된다. 상태는 날개·후류 순환이고 입력은 모드 변위·속도와 돌풍이다. "
               "z = e<super>iωΔt</super>에서의 전달함수로 GAF Q(k)를 만들어 PK 해석에 쓰거나, Newmark 구조 적분과 결합한 "
               "단일 이산시간 계 E x<super>n+1</super> = F x<super>n</super>의 고유치가 단위원을 벗어나는 속도로 플러터를 직접 찾는다."))
    s.append(eq(r"\boldsymbol{\Gamma}^{n+1}=\mathbf{A}_a\boldsymbol{\Gamma}^{n}+\mathbf{B}_a\mathbf{u}^{n+1},\qquad "
                r"\mathbf{Q}(k)=\mathbf{C}_a\left(z\mathbf{I}-\mathbf{A}_a\right)^{-1}\mathbf{B}_a+\mathbf{D}_a,\quad z=e^{2ik\Delta x/c}"))
    s += H2("3.13 초음속과 Mach 1 공력 (M ≥ 1)")
    s.append(P("DLM은 아음속 전용이므로 M &gt; 1에서는 피스톤 이론, Mach box 법, 등압 패널법 가운데 하나를 쓴다. <b>피스톤 이론</b>(Lighthill 1953, "
               "Ashley &amp; Zartarian 1956)은 국소 압력이 국소 수직세에만 의존한다는 고 Mach·고 진동수 근사이다. "
               "1차(4/M), Van Dyke 형(Ackeret 4/β 강성과 (M²-2)/(M²-1) 감쇠 계수), 평균 두께 기울기를 넣은 3차 형을 제공한다."))
    s.append(eq(r"\Delta C_p=-\frac{4}{\beta}\left[\frac{\partial h}{\partial x}+\frac{M^2-2}{M^2-1}\,\frac{ik}{b}h\right],"
                r"\qquad \beta=\sqrt{M^2-1}"))
    s.append(P("<b>Mach box 법</b>(Pines, Dugundji &amp; Neuringer 1955; Zartarian &amp; Hsu 1955)은 선형 초음속 포텐셜 "
               "방정식의 기본해(초음속 소스)를 대각선이 Mach 선과 나란한 상자(Δx = βΔy)로 적분한다. 날개 옆 diaphragm 상자는 "
               "φ = 0(압력차 없음) 조건으로 미지 수직세를 풀고(Evvard 1950), 뒷전 뒤 후류 상자는 Δp = 0으로 둔다. "
               "상자의 영향은 하류 행에만 미치므로 행 단위의 명시적 전진으로 풀리며, 아음속 앞전과 측면 끝단 효과가 포함된다. "
               "모드 형상은 조종면과 나머지 날개를 나누어 보간하므로 힌지와 조종면 옆변에서 기울기가 끊어진다."))
    s.append(eq(r"\phi(x,y)=-\frac{1}{\pi}\iint_{\mathrm{Mach\ cone}}\frac{w(\xi,\eta)\,e^{-i\lambda(x-\xi)}\cos(\kappa R)}{R}\,d\xi\,d\eta,"
                r"\quad R=\sqrt{(x-\xi)^2-\beta^2(y-\eta)^2},\ \lambda=\frac{\omega M^2}{U\beta^2},\ \kappa=\frac{\omega M}{U\beta^2}"))
    s.append(P("<b>등압 패널법</b>(aero_method zona7, ZONA51형)은 DLM과 같은 상자와 미지수(상자마다 ΔCp 하나)를 쓰고, 초음속 이중판 핵함수를 "
               "시위 방향은 닫힌 식으로, 날개폭 방향은 유한부로 적분한다. 서로 간섭하는 여러 양력면과 비공면 배치를 다룬다."))
    s.append(P("<b>M = 1</b>에서는 aero_method sonic을 쓴다. 아음속과 초음속 선형 이론의 핵함수는 M → 1에서 같은 유한한 극한을 가지며, 등압 패널법의 "
               "핵함수를 이 극한으로 바꾼 것이다. 하류로 x₀, 옆으로 r 떨어진 점에 대한 소스 해의 극한은 다음과 같고, 상류로는 영향이 없다."))
    s.append(eq(r"\frac{e^{-i\lambda x_0}\cos(\kappa R)}{R}\ \rightarrow\ \frac{1}{2x_0}\,"
                r"\exp\left[-\frac{i\omega}{2U}\left(x_0+\frac{r^2}{x_0}\right)\right]\quad (x_0>0),\qquad 0\quad (x_0\leq 0)"))
    s.append(P("정상 극한은 R. T. Jones의 세장날개 이론(CL_α = πAR/2)이다. 충격파와 두께가 없는 선형 이론이므로 얇고, 세장하거나 충분히 빠르게 "
               "진동하는 날개에 맞는다. 가로세로비가 크고 두꺼운 날개의 저주파 문제는 M = 1 바로 아래의 TSD로 푸는 편이 낫다. "
               "정확히 M = 1에서 비교할 시험값은 없어, 이 방법은 해석해와 M = 1.001의 zona7 결과로만 확인했다."))
    s.append(P("<b>M ≥ 1의 동체</b>(bodyN, 자동 동체, CAERO2)는 sonic과 zona7에서 구조와 함께 움직인다. 동체 축을 따라 놓은 선 이중판으로 "
               "가로 흐름의 선형 해를 구하고(높은 진동수에서는 단면의 2차원 압축성 해로 이어짐), body_method slender이면 세장체 이론을 쓴다. "
               "날개가 붙은 동체의 간섭은 동체를 둘러싼 등압 패널 튜브(Woodward 1968)를 날개 상자와 함께 풀어 얻고, 날개가 붙지 않은 동체(날개 아래 외부 장착물)는 동체 축에서 날개와 연성한다. 동체 안으로 들어간 날개 상자는 "
               "동체 표면에서 잘라 쓴다. 원뿔의 엄밀해, 세장 날개-동체의 하중 이월, 반모델과 전체 모델의 일치로 확인했으며, "
               "검증 사례 17의 날개-동체 모형(동체 정지)을 M 1.05, 1.1, 1.2에서 ZAERO 출력과 같은 격자로 비교하면 15개 점의 감쇠 부호가 모두 같고, 진동수 차이는 평균 1.6 %(최대 6.4 %), "
               "감쇠 g 차이는 평균 0.037이다. 동체를 빼면 평균 4.4 %, 0.097로 커진다. 다만 1차 모드의 g는 이 성긴 격자에서 ZAERO보다 크게 나온다(M 1.2에서 0.21, ZAERO 0.11). "
               "M ≥ 1의 날개-동체 시험값, 그리고 움직이는 동체나 정확히 M = 1인 경우의 외부 기준은 아직 없다."))
    s.append(P("<b>초음속 동체의 두께</b>(body_thickness shock_expansion, M > 1의 zona7)는 단면이 원형인 동체의 양력을 2차 충격파-팽창법(Syvertson과 Dennis, "
               "NACA TN 3527)으로 구해 선형 이론 값을 대신한다. 보고서 표 I의 원뿔-원통 시험(M 3 ~ 6.28)과 비교하면 양력 기울기 차이가 길이 3, 5 지름의 "
               "노즈에서 0.18/rad 이하, 7 지름의 노즈에서 0.25/rad 이하이다(측정값 1.8 ~ 3.6). 보정은 정상 이론이며 진동할 때는 그 순간의 가로 흐름을 따른다. "
               "이 준정상 가정은 외부 기준이 없고, 동체 두께가 날개에 주는 영향은 넣지 않는다. 마하 3 이상에서 쓴다. NACA Report 1307 표 II의 "
               "동체 단독 시험(M 1.5 ~ 2.4)에서는 이 방법의 양력 기울기가 측정보다 평균 29 %, 선형 이론은 5 % 크다."))
    s.append(P("<b>아음속 날개-동체 양력의 비교.</b> 같은 보고서의 뒤가 잘린 동체 시험 10개(M 0.5 ~ 0.9)에서 zona6 동체(body_wake tube)의 양력 기울기는 "
               "측정보다 평균 1 % 크고(범위 -9 ~ +10 %), 압력중심 차이는 동체 길이의 0.025배 이내이다."))
    s.append(P("<b>초음속 날개-동체 양력의 비교.</b> NACA Report 1307 표 II의 시험 42개(M 1.2 ~ 2.4, 동체 반지름/반스팬 0.14 ~ 0.6)에서 FLAAP 선형 이론의 "
               "양력 기울기는 측정보다 평균 8 % 크고(표준편차 9 %, 범위 -11 ~ +23 %), 압력중심은 평균 동체 길이의 0.017배 뒤에 있다. 형상과 마하수가 같은 두 시험도 "
               "서로 10 % 다르다. 원통에 붙은 날개의 파동방정식을 격자에서 직접 푼 독립 해와는 날개와 동체의 양력이 모두 4 % 안에서 맞으므로, 이 차이는 "
               "점성과 두께가 없는 선형 이론 자체의 차이다. 표의 19번과 20번 행은 시위, 날개 위치, 가로세로비가 서로 바뀌어 있어 바로잡아 썼다."))
    s.append(P("<b>날개-동체-꼬리날개 양력의 비교.</b> 같은 보고서 표 III의 시험은 꼬리날개가 주날개의 후류 안에 있다. 초음속 시험 20개(M 1.25 ~ 1.99) 가운데 "
               "16개에서 양력 기울기는 측정보다 평균 3 % 크고(범위 -10 ~ +18 %), 압력중심 차이는 동체 길이의 0.04배 이내이다. 스팬이 같은 직사각형 날개와 "
               "꼬리날개를 가진 나머지 4개에서는 14 ~ 19 % 작다. 선형 이론의 평평한 후류에는 말려 올라간 익단 와류가 없기 때문이며, 보고서의 방법도 이 와류를 "
               "따로 넣는다. 아음속 시험 6개(형상 2개, M 0.2 ~ 0.9)에서는 1 ~ 10 % 크고, 압력중심 차이는 0.02배 이내이다."))
    s.append(P("<b>앞 날개의 후류와 격자.</b> 꼬리날개의 스팬 분할이 앞 날개의 후류선과 맞지 않으면 하중이 상자 수에 따라 크게 달라진다. 위 보고서의 시험 107 ~ 111에서 같은 간격으로 "
               "나누면 양력이 측정값과 -51 ~ +165 % 차이가 났다. align_wakes auto(기본값)는 후류선이 제어점 가까이 지날 때 뒤쪽 면의 분할을 후류선에 맞추고, "
               "yes는 항상 맞추며, no는 주어진 분할을 그대로 두고 경고한다(CFG-MESH-005)."))
    s.append(P("이 방법들은 모두 DLM과 같은 AeroModes, 스플라인, GAF 표 형식을 출력하므로 aero_method만 "
               "바꾸면 PK, K, p, 돌풍, 상태공간 해석이 그대로 동작한다. 사전검증은 M ≤ 1에서 machbox/piston을 "
               "오류로, M &lt; 1.6에서 피스톤 이론을 경고로, M &gt; 0.3의 UVLM을 경고로 표시한다."))
    return s


def sec_theory_zona6_whirl():
    s = []
    s += H2("3.14 날개-동체 비정상 패널법 (ZONA6형)")
    s.append(P("동체가 있는 기체는 날개만의 DLM으로 동체의 부가질량과 날개-동체 간섭을 놓친다. aero_method = zona6 은 "
               "ZONA6(Chen, Lee &amp; Liu 1993)의 구조를 따라 날개는 DLM 상자(미지수 ΔCp)로 두고, 동체는 평평한 사각 패널로 "
               "닫힌 3-D 표면을 만들어 각 패널에 일정 세기의 비정상 소스 σ를 둔다. 두 미지수 집합을 주파수 영역에서 함께 푼다."))
    s.append(eq(r"\mathbf{D}_{ww}\Delta\mathbf{C}_p+\mathbf{V}_{wb}\boldsymbol{\sigma}=\frac{\partial h}{\partial x}+\frac{ik}{b}h,"
                r"\qquad \mathbf{D}_{bw}\Delta\mathbf{C}_p+\mathbf{V}_{bb}\boldsymbol{\sigma}="
                r"\mathbf{n}\cdot\frac{\partial\mathbf{d}}{\partial x}+\frac{ik}{b}\mathbf{n}\cdot\mathbf{d}"))
    s.append(P("D<sub>ww</sub>는 DLM 수직세 영향계수, D<sub>bw</sub>는 같은 이중격자 핵을 동체 패널 중심에서 계산한 것이다. "
               "V<sub>wb</sub>, V<sub>bb</sub>는 단위 소스 패널이 만드는 속도이다. 압축성 자유공간 소스 "
               "G = -exp(iW(Mx<sub>0</sub> - R))/(4πR), R² = x<sub>0</sub>² + β²(y<sub>0</sub>² + z<sub>0</sub>²) 를 "
               "정상 Prandtl-Glauert 부분과 매끄러운 비정상 나머지로 나누어, 정상 부분은 늘린 좌표에서 Hess-Smith 식으로 "
               "패널 위에서 정확히 적분하고 나머지는 Gauss 점으로 적분한다. 동체 압력은 소스 포텐셜과 날개 압력 이중판의 "
               "압력장을 더해 얻는다."))
    s.append(eq(r"C_p^{\,b}=-2\left(\frac{ik}{b}\phi+\frac{\partial\phi}{\partial x}\right)+C_p^{\,\mathrm{doublet}},"
                r"\qquad Q_{ij}=\mathbf{h}_i^{T}\mathbf{A}\,\Delta\mathbf{C}_{p,j}-(\mathbf{n}\cdot\mathbf{d}_i)^{T}\mathbf{A}\,C^{\,b}_{p,j}"))
    s.append(P("동체 안쪽을 지나는 날개 상자(carry-through)에는 경계조건 대신 순환의 연속을 준다. 와류는 유체 안에서 끝날 수 없으므로 "
               "노출된 날개 뿌리 띠의 순환이 동체를 가로질러 반대쪽 뿌리까지 이어져야 한다. 이 조건이 없으면 동체 옆에 실제로는 없는 "
               "뿌리 와류가 생겨 꼬리날개의 내리흐름이 작아진다."))
    s.append(P("일반화 공력은 날개 상자(동체 안쪽 상자는 제외, 그 하중은 동체 압력으로 전달)와 동체 패널의 합이다. "
               "원 ZONA6 과 달리 동체에는 소스만 두고 동체 이중판·동체 후류는 없으며, 정상 두께 효과가 없는 자유류 주위 선형 이론이다. "
               "aero_method = auto 는 M &lt; 1에서 body 키가 있으면 zona6, 없으면 DLM 을 고른다. M ≥ 1의 동체는 3.13절에 있다."))

    s += H2("3.15 프로펠러·로터 whirl flutter")
    s.append(P("whirl 경로는 탄성 파일런(또는 마스트) 위의 강체 로터를 다룬다. 허브에서 L 만큼 뒤(아래)에 있는 피벗에 대한 "
               "파일런의 두 기울기 자유도 q = [q<sub>1</sub>, q<sub>2</sub>]만 남긴다. forward mode 는 로터 축이 비행 방향(-x)으로 "
               "축류를 받는 프로펠러, upward mode 는 축이 수직(+z)이고 비행 속도가 축에 수직인 로터(edgewise)이다. "
               "피벗에 대한 운동방정식은 다음과 같다."))
    s.append(eq(r"\mathbf{M}\ddot{\mathbf{q}}+\left(\mathbf{C}_s+\mathbf{G}+\mathbf{C}_a(V)\right)\dot{\mathbf{q}}"
                r"+\left(\mathbf{K}_s+\mathbf{K}_a(V)\right)\mathbf{q}=0,\qquad "
                r"G_{ij}=I_p\,\Omega\;\mathbf{a}_i\cdot(\mathbf{a}_j\times\mathbf{e}_s)"))
    s.append(P("M = diag(I<sub>1</sub>, I<sub>2</sub>)는 피벗에 대한 파일런+로터 관성, K<sub>s</sub>와 C<sub>s</sub>는 피치·요 "
               "스프링과 구조 감쇠, G는 로터 극관성 I<sub>p</sub>와 회전 속도 Ω에 의한 자이로 연성(반대칭)이다. 준정상 공력 강성 "
               "K<sub>a</sub> = -∂Q/∂q 와 감쇠 C<sub>a</sub> = -∂Q/∂(dq/dt) 는 피벗에 대한 일반화 모멘트 "
               "Q<sub>i</sub> = a<sub>i</sub>·(M<sub>hub</sub> + L e<sub>s</sub> × F<sub>hub</sub>)의 중앙 차분으로 얻는다. "
               "허브 하중은 날개요소 적분(반경 Gauss, 방위각 평균)으로 구하며, 각 요소에서 자유류, 유도 유입, 파일런 회전에 의한 "
               "허브 병진 속도와 회전 속도를 더하고 선형 양력 c<sub>l</sub> = aα(c<sub>l,max</sub>에서 자름)와 일정 형상항력을 쓴다. "
               "유도 유입은 Glauert 운동량 이론(섭동마다 다시 풀기 / 트림 값 고정 / 없음 = Houbolt-Reed 고전 띠 이론)이다."))
    s.append(P("<b>플래핑 블레이드.</b> 힌지형(오프셋 e)과 짐벌형 로터에서는 블레이드의 플래핑 각을 다중블레이드 좌표 "
               "β<sub>k</sub> = β<sub>0</sub> + β<sub>b</sub> cos ψ<sub>k</sub> + β<sub>a</sub> sin ψ<sub>k</sub> 로 바꾸어 원추각과 원판의 두 기울기를 "
               "자유도로 더한다. 원심력 강성, 코리올리 항, 힌지 스프링과 감쇠, 피치-플랩 연성 δ<sub>3</sub>를 포함한다."))
    s.append(P("상태행렬의 고유치 p를 속도 sweep 에서 추적하고 p 방법과 같이 g = 2Re(p)/|Im(p)|, f = |Im(p)|/2π 로 "
               "g = 0 교차를 찾는다(Houbolt &amp; Reed 1962, Reed 1966). 각 가지는 축 끝 궤적의 회전 방향이 Ω와 같은지로 "
               "전진(forward) / 후진(backward) whirl 로 분류한다. 방위각 평균은 축류 중 등방 로터(날개 3개 이상)에서 정확하고, "
               "edgewise 비행에서는 주기계의 상수 계수 근사이다."))
    return s


# --------------------------------------------------------------------------- validation (chapter 4)
# Chapter 4 is rendered from validation/REPORT.md (written by validation/report.py), so the white paper and the
# validation report always carry the same numbers.  REPORT.md chapter n -> section 4.idx (VAL_ORDER); each
# "### n.m [level] title" subsection -> 4.idx.m with its reference level coloured.  SUPPLEMENTS add white-paper
# figures/tables that come from the example runs (output/) rather than from the validation scripts.
import re as _re  # noqa: E402
import json  # noqa: E402
import textwrap as _tw  # noqa: E402

LEVELS = (("1순위 실험", GREEN), ("2순위 타 해석", BLUE), ("3순위 해석해", AMBER), ("기준 없음", GREY))
S["vcode"] = ParagraphStyle("vcode", parent=S["code"], fontSize=6.3, leading=8.0, borderPadding=4,
                            spaceBefore=2, spaceAfter=8)
CODE_W = 126                       # Consolas 6.3 pt characters per line in the code box
_SKIP = _re.compile(r"^(\*\*검증 대상|\*\*비교 기준|- \*\*(1순위|2순위|3순위|자기일관성)|\*\*판정|<!--)")

def _level(tag):
    for lab, col in LEVELS:
        if tag.startswith(lab):
            return col
    return INK


def _md_cells(ln):
    cells = _re.split(r"(?<!\\)\|", ln.strip().strip("|"))
    return [mdinline(c.strip().replace("\\|", "|")) for c in cells]


def _plain_len(c):
    return len(_re.sub(r"<[^>]+>", "", c).replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">"))


def _fit_columns(rows, font, pad=13.0):
    """Column widths: no word or number is broken, the rest of the width goes to the columns with long text."""
    def width(c):
        return pdfmetrics.stringWidth(_re.sub(r"<[^>]+>", "", c).replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">"),
                                      "MalgunBd", font)
    cols = list(zip(*rows))
    low = [pad + min(95.0, max(width(w) for c in col for w in (c.split() or [""]))) for col in cols]
    low = [max(lo, pad + max(width(c) for c in col)) if max(map(_plain_len, col)) <= 9 else lo for lo, col in zip(low, cols)]
    full = [pad + max(width(c) for c in col) for col in cols]
    if sum(low) >= TEXT_W:
        return [TEXT_W * x / sum(low) for x in low]
    extra = [max(0.0, f - lo) ** 0.6 for f, lo in zip(full, low)]
    k = (TEXT_W - sum(low)) / (sum(extra) or 1.0)
    return [lo + k * e for lo, e in zip(low, extra)] if sum(extra) else [TEXT_W * x / sum(low) for x in low]


def md_table_flow(lines, consistency, ref):
    rows = [_md_cells(ln) for ln in lines if not set(ln.replace("|", "").strip()) <= set("-: ")]
    if not rows:
        return []
    n = max(len(r) for r in rows)
    rows = [r + [""] * (n - len(r)) for r in rows]
    out = []
    note = None
    if consistency and len(rows) > 21:
        note = f"(표의 나머지 {len(rows) - 19}행은 생략: validation/REPORT.md {ref}절 참조)"
        rows = rows[:19]
    font = 7.2 if n <= 6 else 6.8
    col_w = _fit_columns(rows, font)
    out += table(rows, col_w, font=font, keep=len(rows) < 16)
    if note:
        out.append(P(note, "small"))
    return out


def md_code_flow(lines, consistency, ref):
    body = []
    for ln in lines:
        if ln.lstrip().startswith("figure:"):
            continue
        ln = ln.rstrip()
        if len(ln) <= CODE_W:
            body.append(ln)
        else:
            ind = len(ln) - len(ln.lstrip())
            body += _tw.wrap(ln, CODE_W, subsequent_indent=" " * (ind + 4), break_on_hyphens=False,
                             break_long_words=True)
    while body and not body[-1].strip():
        body.pop()
    if not body:
        return []
    limit = 30 if consistency else 80
    out = []
    cut = len(body) - limit
    if cut > 0:
        body = body[:limit]
    out.append(Preformatted("\n".join(body), S["vcode"]))
    if cut > 0:
        out.append(P(f"(로그의 나머지 {cut}줄은 생략: validation/REPORT.md {ref}절 참조)", "small"))
    return out


def md_blocks(lines, seen, consistency=False, ref="", title=""):
    """REPORT.md block lines -> flowables (paragraphs, bullets, tables, logs, figures)."""
    out, para, i = [], [], 0

    def flush():
        if para:
            out.append(P(mdinline(" ".join(para))))
            para.clear()
    while i < len(lines):
        ln = lines[i]
        st = ln.strip()
        if st.startswith("```"):
            flush()
            j = i + 1
            while j < len(lines) and not lines[j].strip().startswith("```"):
                j += 1
            out += md_code_flow(lines[i + 1:j], consistency, ref)
            i = j + 1
            continue
        if st.startswith("|"):
            flush()
            j = i
            while j < len(lines) and lines[j].strip().startswith("|"):
                j += 1
            out += md_table_flow(lines[i:j], consistency, ref)
            i = j
            continue
        m = _re.match(r"^!\[([^\]]*)\]\(([^)]+)\)", st)
        if m:
            flush()
            name = Path(m.group(2)).name
            if name not in seen:
                seen.add(name)
                cap = mdinline(m.group(1)) or mdinline(title)
                out += figure(VAL / m.group(2), cap, max_h=95 * mm)
            i += 1
            continue
        if st.startswith("- "):
            flush()
            out += bullets([mdinline(st[2:])])
            i += 1
            continue
        if not st:
            flush()
        elif _re.match(r"^\*\*[^*]+\*\*$", st):          # a bold line on its own: heading of the table below it
            flush()
            out.append(Paragraph(mdinline(st), ParagraphStyle("bh", parent=S["body"], keepWithNext=1)))
        else:
            para.append(st)
        i += 1
    flush()
    return out


def _summary_fields(md):
    rows = []
    for ln in _re.findall(r"^<!-- summary \| (.*) -->$", md, flags=_re.M):
        f = [c.strip() for c in ln.split(" | ")]
        if len(f) == 5:
            rows.append(f)
    return rows


def chapter_table(md, caption):
    """Number of compared cases per reference level and the verdict of every capability chapter."""
    rows = [["절", "검증 기능", "실험", "타 해석", "해석해", "판정"]]
    for i, f in enumerate(_summary_fields(md), 1):
        rows.append([f"4.{i}"] + [mdinline(c) for c in f])
    return table(rows, [9 * mm, 44 * mm, 14 * mm, 15 * mm, 15 * mm, 73 * mm], font=7.2, caption=caption) if len(rows) > 1 else []


def fig_differences():
    """Dot plot of every compared number (case.txt ``table compare``), one row per case, colour = reference level."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("val_report", VAL / "report.py")
    rep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rep)
    cases = [c for c in rep.load_cases()[0] if any(isinstance(r.get("diff_pct"), (int, float)) for r in c["compare"])]
    if not cases:
        return None
    col = {"experiment": GREEN, "other code": BLUE, "analytic": AMBER, "none": GREY}
    lim = 40.0
    fig, ax = plt.subplots(figsize=(8.6, 0.23 * len(cases) + 1.1))
    for y, c in enumerate(cases):
        d = np.array([r["diff_pct"] for r in c["compare"] if isinstance(r.get("diff_pct"), (int, float))], float)
        ax.plot(np.clip(d, -lim, lim), np.full(d.size, y), "o", ms=4.2, alpha=0.65, mew=0, color=col[c["level"]])
        for side in (-1, 1):
            n = int(np.sum(side * d > lim))
            if n:
                ax.annotate(f"{n}", (side * lim, y), xytext=(side * 7, 0), textcoords="offset points", fontsize=7, color=INK, ha="center", va="center")
    ax.axvspan(-5, 5, color=GREEN, alpha=0.08, lw=0)
    ax.axvline(0, color=INK, lw=0.7)
    ax.set_yticks(range(len(cases)), [f"#{int(c['number'])}" for c in cases], fontsize=7.5)
    ax.set_ylim(len(cases) - 0.4, -0.6)
    ax.set_xlim(-lim - 3, lim + 3)
    ax.set_xlabel("FLAAP / reference - 1  [%]", fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    ax.grid(axis="x", lw=0.4, alpha=0.4)
    for k in ("top", "right"):
        ax.spines[k].set_visible(False)
    names = {"experiment": "experiment", "other code": "other code", "analytic": "analytic"}
    h = [plt.Line2D([], [], marker="o", ls="", ms=5, color=col[k], label=names[k]) for k in names if any(c["level"] == k for c in cases)]
    ax.legend(handles=h, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
    fig.tight_layout()
    f = FIG / "validation_differences.png"
    fig.savefig(f, dpi=200)
    plt.close(fig)
    return f


def val_intro(md):
    s = []
    s += H1("4. 검증")
    s.append(P("이 장은 validation/REPORT.md에서 자동으로 만든다. 사례마다 폴더 하나(validation/&lt;번호_이름&gt;/)에 입력 파일, 결과, 설명, "
               "비교표(case.txt), 사용 예제 PPT가 있으며 모든 수치는 저장소의 설정 파일로 다시 계산할 수 있다."))
    s.append(P("<b>검증 원칙.</b> 각 절의 제목은 <b>검증한 해석 기능</b>이고 사례는 그 아래 항목이다. 비교 기준의 우선순위는 "
               f"<font color='{GREEN}'><b>1순위 실험</b></font>, <font color='{BLUE}'><b>2순위 독립된 다른 해석·코드</b></font>, "
               f"<font color='{AMBER}'><b>3순위 해석해</b></font>이다. 차이는 (FLAAP − 기준) / 기준이다. 약 5 %를 넘는 차이에는 이유를 적고, "
               "그 이유를 하나씩 바꿔 계산해 확인했으면 '확인됨', 그럴듯하지만 시험하지 않았으면 '유력한 후보', 찾지 못했으면 '모름'으로 적는다."))
    s.append(P(mdinline(case_total(md)) + " 판정 기준: 일치 = 대표값이 모두 5 % 안, 대체로 일치 = 15 % 안이고 경향이 같음, 그 밖은 "
               "차이 큼 또는 일부만 비교."))
    s += chapter_table(md, "기능별 비교 사례 수와 판정 (#n: 사례 번호)")
    f = fig_differences()
    if f:
        s += figure(f, "모든 비교값의 차이. 한 줄이 한 사례, 점 하나가 비교값 하나이다. 옅은 띠는 ±5 %이고, 양 끝의 숫자는 ±40 %를 넘는 값의 개수이다",
                    max_h=200 * mm)
    rows = case_overview(md)
    if rows:
        s += table([r[:4] + r[5:] for r in rows], [10 * mm, 84 * mm, 28 * mm, 18 * mm, 30 * mm], font=7.2,
                   caption="검증 사례 목록 (대표 결과는 각 절의 첫 문단)", keep=False)
    return s


def val_chapter(md, n, seen):
    ch = md_chapter(md, n)
    if not ch:
        return []
    lines = ch.splitlines()
    title = _re.sub(rf"^## {n}\.\s*", "", lines[0]).strip()
    s = []
    s.append(CondPageBreak(90 * mm))
    s += H2(f"4.{n} {mdinline(title)}")
    pre, subs, cur = [], [], None
    for ln in lines[1:]:
        m = _re.match(r"^### \d+\.(\d+) \[([^\]]+)\]\s*(.*)$", ln)
        if m:
            cur = [m.group(1), m.group(2), m.group(3), []]
            subs.append(cur)
            continue
        (cur[3] if cur else pre).append(ln)
    if subs:
        s += val_basis(md, n)
    s += md_blocks([ln for ln in pre if not _SKIP.match(ln.strip())], seen, title=title)
    for sub, tag, ttl, body in subs:
        s += H3(f"4.{n}.{sub} <font color='{_level(tag)}'>[{mdinline(tag)}]</font> {mdinline(ttl)}")
        s += md_blocks(body, seen, ref=f"{n}.{sub}", title=ttl)
    return s


def sec_validation(md):
    s = val_intro(md)
    seen = set()
    for n in (int(x) for x in _re.findall(r"^## (\d+)\. ", md, flags=_re.M)):
        s += val_chapter(md, n, seen)
    return s


def sec_examples(R):
    s = []
    s += H2("2.8 예제 설정과 실행 결과")
    s.append(P("저장소의 configs/ 폴더에는 모든 경로의 예제가 들어 있으며, tools/run_all_configs.py가 이를 일괄 실행한다. "
               "아래 표는 이 백서 작성 시의 실행 결과이다."))
    rows = [["설정 파일", "상태", "시간 [s]", "주요 결과"]]
    for cfg, r in sorted(R.items()):
        sm = r.get("summary") or {}
        key = ""
        for k in ("flutter_pk", "flutter_p", "flutter_k"):
            if sm.get(k):
                key = f"{k[8:]}: {sm[k]['kind']} V = {fmt(sm[k]['velocity'])} m/s, f = {fmt(sm[k]['freq_hz'], 2)} Hz"
                break
        if not key:
            if "V_divergence" in sm:
                key = (f"V_div = {fmt(sm['V_divergence'])} m/s" if isinstance(sm["V_divergence"], (int, float))
                       else "해석한 범위에서 발산 없음")
            elif "alpha_deg" in sm:
                key = f"α = {fmt(sm['alpha_deg'], 3)}°, δ_e = {fmt(sm.get('elevator_deg'), 3)}°"
            elif "peak_nz" in sm:
                key = f"n_z,max = {fmt(sm['peak_nz'], 2)}, δ_max = {fmt(abs(sm.get('peak_control_deg') or 0.0), 2)}°"
            elif "cp_min" in sm:
                key = f"Cp_min = {fmt(sm['cp_min'], 3)}, 초음속 격자 {sm.get('n_supersonic')}"
            elif "critical_H" in sm:
                key = f"root.Mx 임계 H = {fmt(sm['critical_H'].get('root.Mx'), 0)} m"
            elif "A_bar" in sm:
                key = f"A-bar(root.Mx) = {fmt(sm['A_bar'].get('root.Mx'), 0)}"
            elif "V_f_closed" in sm:
                key = f"V_f 개루프 {fmt(sm['V_f_open'], 2)} → 폐루프 {fmt(sm['V_f_closed'], 2)} m/s"
                # rows carry Mx_reduction (built-in law) or root.Mx.fsm:reduction (general controller: one column per output)
                red = [100 * r.get("Mx_reduction", r.get("root.Mx.fsm:reduction")) for r in (sm.get("gla") or {}).get("rows", [])
                       if r.get("Mx_reduction", r.get("root.Mx.fsm:reduction")) is not None]
                if red:
                    key += f", GLA Mx -{fmt(min(red))}~{fmt(max(red))} %"
            elif "margins" in sm:
                mg = sm["margins"]
                key = f"V = {fmt(mg['V'])}: GM_low {fmt(mg.get('gm_lower_db'), 2)} dB, PM {fmt(mg.get('pm_deg'))}°"
            elif "V_f_linear" in sm:
                key = f"V_f {fmt(sm['V_f_linear'], 2)}, LCO 시작 {fmt(sm.get('V_f0'), 2)} m/s"
            elif "lco" in sm:
                key = f"V = {fmt(sm['lco']['V'])}: {sm['lco']['kind']}, A = {fmt(sm['lco'].get('amplitude_deg'), 3)}°"
            elif "CL_alpha_per_rad" in sm:
                key = f"CLα = {fmt(sm['CL_alpha_per_rad'], 3)}/rad, e = {fmt(sm.get('span_efficiency'), 4)}"
            elif "dCL_gust_peak" in sm:
                key = f"ΔCL_gust,max = {fmt(sm['dCL_gust_peak'], 4)} @ t = {fmt(sm.get('t_peak'), 3)} s"
            elif "CT_mean_last_cycle" in sm:
                key = (f"|CL|₁ = {fmt(sm.get('CL_1st_harmonic_amplitude'), 4)}, "
                       f"C_T = {sm['CT_mean_last_cycle']:.2e}")
            elif "CL_final_over_steady" in sm:
                key = f"CL = {fmt(sm['CL_final'], 4)} ({fmt(100 * sm['CL_final_over_steady'], 1)} % 정상 VLM)"
            elif "frequencies_hz" in sm:
                key = "f = " + ", ".join(fmt(f, 2) for f in sm["frequencies_hz"][:4]) + " Hz"
        s_ok = "정상" if r["status"] == "ok" else r["status"]
        rows.append([cfg, s_ok, fmt(r.get("elapsed_s")), key])
    s += table(rows, [62 * mm, 14 * mm, 14 * mm, 80 * mm], caption="예제 설정 실행 결과", font=7.2, keep=False)
    s += example_figures(R)
    return s


def example_figures(R):
    """Figures of example runs: they show what the output looks like, not its accuracy (that is chapter 4)."""
    s = [P("<b>예제 결과 그림.</b> 아래 그림은 출력의 모양을 보이는 예이며 정확도의 근거가 아니다.", "h3")]
    for fn, args, cap, h in (
            (fig_modes, ("modal_agard", "agard"), "AGARD 445.6 날개의 고유 모드를 공력 격자에 보간한 모습 (예제 modal)", 55),
            (fig_cp, ("flutter_agard_M0901", "agard", 0.1, (0, 1)), "AGARD 445.6, M = 0.901, k ≈ 0.1의 모드별 진동 압력 ΔCp (실수부, 허수부)", 60),
            (fig_flutter_compare, ("flutter_goland_all", "goland"), "Goland 날개의 V-g / V-f (예제 flutter/ex2). 실선 PK, 점 K, 파선 p 방법. ★: 플러터점", 105),
            (fig_tsd_steady, (), "TSD 정상해, AGARD 445.6 M = 0.954. 검은 선은 음속선", 70),
            (fig_timehist, ("uvlm_gust", "timehist_uvlm.txt", ["CL", "CD", "Cm"], "uvlm_gust_hist"), "1-cos 돌풍에 대한 UVLM 계수의 시간 이력 (예제 uvlm/ex5)", 70),
            (fig_curves, ("gust_goland_continuous", "curves_turbulence_psd.txt", ["eta:mode 1", "eta:mode 2", "etadd:mode 1"], "psd", "von Kármán 난류 응답 PSD"),
             "연속 난류 응답의 PSD (예제 gust/ex2)", 65),
            (fig_timehist, ("maneuver_demo_checked", "timehist_maneuver.txt", ["elevator [deg]", "n_z", "root.Mx.fsm", "root.My.fsm"], "maneuver_wp",
                            "CS-25.331(c)(2) checked maneuver, V = 100 m/s"), "체크 피치 기동의 시간 이력 (예제 maneuver/ex1)", 95)):
        f = fn(*args)
        if f:
            s += figure(f, cap, max_h=h * mm)
    return s


def sec_limits():
    s = []
    s += H2("2.9 적용 범위와 한계")
    s += bullets([
        "DLM은 아음속 선형 이론이다. M &gt; 0.9에서는 TSD 경로를, M = 1에서는 sonic, M &gt; 1에서는 zona7이나 Mach box(또는 M ≳ 1.6에서 피스톤 이론)를 써야 한다. "
        "sonic과 초음속 방법은 선형 이론이라 M = 1과 낮은 초음속에서 두께·점성 효과를 포함하지 않는다.",
        "UVLM/VLM은 비압축성, 얇은 양력면, 부착 유동 가정이다. 박리, 실속, 두께 효과는 포함하지 않는다.",
        "TSD 솔버는 평면 반날개(꺾인 날개는 여러 사다리꼴을 이은 것) 하나를 푼다(계수는 고전, Ames, NLR 가운데 고른다). 여러 면이 있는 모델은 면마다 보정을 더하며(tsd_increment), 면 사이의 정상 간섭은 없다. 기본은 비점성이다. tsd_reynolds를 주면 난류 경계층을 "
        "함께 풀지만(NASA TP-3197의 지연 유입법) 부착 유동에 한정되고, 강한 충격파로 박리가 뒷전까지 이어지면 해를 얻지 못한다. 따라서 천음속에서 "
        "감쇠가 급히 줄어드는 구간의 정량 예측에는 한계가 있다(4장의 천음속 사례).",
        "Roger RFA의 정확도는 k 범위와 지연항 수에 좌우된다. 긴 기체의 돌풍 하중은 꼬리까지의 위상 지연 때문에 k 간격이 성기면 크게 "
        "틀릴 수 있다. FLAAP은 표의 k 사이에서도 근사 오차와 위상 간격을 확인해 경고하며, 이때는 공력 표를 직접 쓰는 주파수영역 해법을 쓴다.",
        "외부 모달 결과의 단위는 사용자가 length_scale, mass_scale로 맞춰야 한다(예: in → m 0.0254).",
        "STL 형상의 쉘 모델은 중립면 추출과 균일 두께를 가정한다. 복잡한 조립체는 tet10 고체 또는 상용 FE를 권장한다.",
        "freeplay LCO는 단일 조종면 힌지의 구간선형 강성을 다룬다. 마찰과 여러 비선형 요소, 고차 조화항은 시간적분과 조화균형법(lco_harmonics)으로 다룬다.",
        "ZONA6형 날개-동체 패널법은 M &lt; 1 선형 이론이고 동체에는 소스만 둔다(동체 이중판·후류 없음). M ≥ 1의 동체는 축 이중판과 간섭 튜브로 다루며, 동체 두께의 영향과 동체 와류는 없다.",
        "whirl 경로의 forward / upward mode 는 파일런 2 자유도와 강체 또는 플래핑 블레이드를 다룬다. 블레이드의 리드래그와 비틀림, 회전수 변동은 "
        "없다. 유한 블레이드의 양력 감소(가로세로비, 비정상 지연)를 켜지 않은 기본 띠 이론은 프로펠러 시험보다 플러터 속도를 낮게 준다(4장).",
    ])
    return s


def sec_refs():
    s = []
    s += H2("3.16 참고문헌")
    refs = [
        "Albano, E., Rodden, W.P., A doublet-lattice method for calculating lift distributions on oscillating surfaces in subsonic flows, AIAA J. 7(2), 1969.",
        "Rodden, W.P., Taylor, P.F., McIntosh, S.C., Further refinement of the subsonic doublet-lattice method, J. Aircraft 35(5), 1998.",
        "Harder, R.L., Desmarais, R.N., Interpolation using surface splines, J. Aircraft 9(2), 1972.",
        "Roger, K.L., Airplane math modeling methods for active control design, AGARD CP-228, 1977.",
        "Karpel, M., Design for active flutter suppression and gust alleviation using state-space aeroelastic modeling, J. Aircraft 19(3), 1982.",
        "Hassig, H.J., An approximate true damping solution of the flutter equation by determinant iteration, J. Aircraft 8(11), 1971.",
        "Goland, M., The flutter of a uniform cantilever wing, J. Appl. Mech. 12(4), 1945.",
        "Yates, E.C., AGARD standard aeroelastic configurations for dynamic response I - Wing 445.6, AGARD R-765, 1985; "
        "NASA TM-100492, 1987.",
        "Patil, M.J., Hodges, D.H., Cesnik, C.E.S., Limit-cycle oscillations in high-aspect-ratio wings, J. Fluids Struct. 15, 2001.",
        "Wang, Z., Chen, P.C., Liu, D.D., Mook, D.T., Patil, M.J., Time domain nonlinear aeroelastic analysis for HALE wings, "
        "AIAA 2006-1640.",
        "Murua, J., Palacios, R., Graham, J.M.R., Applications of the unsteady vortex-lattice method in aircraft "
        "aeroelasticity and flight dynamics, Prog. Aerosp. Sci. 55, 2012.",
        "Savino, A. et al., Goland wing flutter with the mid-fidelity solver DUST (Table 2: exact natural frequencies, "
        "3-D flutter results), Energies 14, 2021.",
        "Bisplinghoff, R.L., Ashley, H., Halfman, R.L., Aeroelasticity, Addison-Wesley, 1955.",
        "Sears, W.R., Some aspects of non-stationary airfoil theory and its practical application, J. Aeronaut. Sci. 8(3), 1941.",
        "Batina, J.T., Efficient algorithm for solution of the unsteady transonic small-disturbance equation, J. Aircraft 25(7), 1988.",
        "Murman, E.M., Cole, J.D., Calculation of plane steady transonic flows, AIAA J. 9(1), 1971.",
        "Bathe, K.J., Dvorkin, E.N., A four-node plate bending element based on Mindlin/Reissner plate theory and a mixed interpolation, IJNME 21, 1985.",
        "Tang, D., Dowell, E.H., Flutter and limit-cycle oscillations of a wing with control surface freeplay, J. Aircraft / AIAA papers, 1990s-2010s.",
        "Conner, M.D., Tang, D.M., Dowell, E.H., Virgin, L.N., Nonlinear behavior of a typical airfoil section with control surface freeplay, J. Fluids Struct. 11, 1997.",
        "Ricketts, R.H., Doggett, R.V., Wind-tunnel experiments on divergence of forward-swept wings, NASA TP-1685, 1980.",
        "Vasconcellos, R., Abdelkefi, A., Marques, F.D., Hajj, M.R., Airfoil control surface discontinuous nonlinearity experimental assessment and numerical model validation, J. Vib. Control 22(6), 2016.",
        "Sutherland, A.N., A demonstration of pitch-plunge flutter suppression using LQG control, ICAS 2010; Aeroservoelastic analysis, design and wind tunnel testing of a three degree-of-freedom binary flutter model, MSc dissertation, Univ. of the Witwatersrand, 2011.",
        "Katz, J., Plotkin, A., Low-Speed Aerodynamics, 2nd ed., Cambridge University Press, 2001.",
        "Simpson, R.J.S., Palacios, R., Murua, J., Induced-drag calculations in the unsteady vortex lattice method, AIAA J. 51(7), 2013.",
        "Wagner, H., Über die Entstehung des dynamischen Auftriebes von Tragflügeln, ZAMM 5(1), 1925.",
        "Küssner, H.G., Zusammenfassender Bericht über den instationären Auftrieb von Flügeln, Luftfahrtforschung 13, 1936.",
        "Garrick, I.E., Propulsion of a flapping and oscillating airfoil, NACA Report 567, 1936.",
        "Ashley, H., Zartarian, G., Piston theory - a new aerodynamic tool for the aeroelastician, J. Aeronaut. Sci. 23(12), 1956.",
        "Pines, S., Dugundji, J., Neuringer, J., Aerodynamic flutter derivatives for a flexible wing with supersonic and subsonic edges, J. Aeronaut. Sci. 22(10), 1955.",
        "Evvard, J.C., Use of source distributions for evaluating theoretical aerodynamics of thin finite wings at supersonic speeds, NACA Report 951, 1950.",
        "Garrick, I.E., Rubinow, S.I., Flutter and oscillating air-force calculations for an airfoil in a two-dimensional supersonic flow, NACA Report 846, 1946.",
        "Dowell, E.H., Aeroelasticity of Plates and Shells, Noordhoff, 1975.",
        "EASA CS-25 Amendment 27: 25.331, 25.341, 25.629; FAA AC 25.629-1B.",
        "Weber, J., Brebner, G.G., Low-speed tests on 45-deg swept-back wings, Part I: pressure measurements on wings of aspect ratio 5, ARC R&amp;M 2882, 1958.",
        "Bland, S.R., Bennett, R.M., Wind-tunnel measurement of propeller whirl-flutter speeds and static-stability derivatives and comparison with theory, NASA TN D-1807, 1963.",
        "Houbolt, J.C., Reed, W.H., Propeller-nacelle whirl flutter, J. Aerospace Sci. 29(3), 1962.",
        "Reed, W.H., Propeller-rotor whirl flutter: a state-of-the-art review, J. Sound Vib. 4(3), 1966.",
        "Rodden, W.P., Johnson, E.H., MSC.Nastran Aeroelastic Analysis User's Guide (example HA146A: BAH wing discrete gust), MSC Software, 1994.",
        "Chen, P.C., Lee, H.W., Liu, D.D., Unsteady subsonic aerodynamics for bodies and wings with external stores including wake effect, J. Aircraft 30(5), 1993.",
        "Hess, J.L., Smith, A.M.O., Calculation of potential flow about arbitrary bodies, Prog. Aerosp. Sci. 8, 1967.",
        "Lamb, H., Hydrodynamics, 6th ed., Cambridge University Press, 1932.",
        "Yates, E.C. et al., Compendium of unsteady aerodynamic measurements / AGARD-AR-211, Test cases for inviscid flow field methods, 1985.",
        "Landahl, M.T., Unsteady Transonic Flow, Pergamon, 1961.",
        "Jones, R.T., Properties of low-aspect-ratio pointed wings at speeds below and above the speed of sound, NACA Report 835, 1946.",
    ]
    for i, r in enumerate(refs, 1):
        s.append(Paragraph(f"[{i}] {r}", S["small"]))
    return s


def cover_figure():
    m = load("modal_agard/modes.txt")
    a = load("modal_agard/aero_mesh.txt")
    if m is None or a is None:
        return
    corners = np.array(a["corners"])
    H = np.array(m["aero_h"])
    span = np.ptp(corners.reshape(-1, 3), axis=0).max()
    fig = plt.figure(figsize=(10, 4.2), facecolor="#122820")
    for i in range(min(3, H.shape[0])):
        ax = fig.add_subplot(1, 3, i + 1, projection="3d", facecolor="#122820")
        _deformed_mesh_axes(ax, corners, H[i], 0.2 * span, "", cmap="YlGn")
        ax.text2D(0.5, 0.03, f"{m['labels'][i]}  {m['freq_hz'][i]:.1f} Hz", transform=ax.transAxes, ha="center",
                  color="#c9d6cf", fontsize=9)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1, wspace=0)
    fig.savefig(FIG / "cover_modes.png", facecolor=fig.get_facecolor())
    plt.close(fig)


def build():
    R = runs_summary()
    md = (VAL / "REPORT.md").read_text(encoding="utf-8") if (VAL / "REPORT.md").exists() else ""
    cover_figure()
    toc = TableOfContents()
    toc.levelStyles = [S["toc1"], S["toc2"]]
    story = [NextPageTemplate("normal"), PageBreak(), Paragraph("목차", S["h1"]), toc, PageBreak()]
    story += sec_summary(R, md)
    story += [PageBreak()]
    story += sec_intro()
    story += sec_func_overview()
    story += sec_arch(R)
    story += sec_examples(R)
    story += sec_limits()
    story += [PageBreak()]
    story += sec_theory_structure()
    story += sec_theory_aero()
    story += sec_theory_flutter()
    story += sec_theory_loads()
    story += sec_theory_nonlinear_ase()
    story += sec_theory_vlm_supersonic()
    story += sec_theory_zona6_whirl()
    story += sec_refs()
    story += [PageBreak()]
    story += sec_validation(md)
    doc = Doc(PDF)
    doc.multiBuild(story)
    print("wrote", PDF, f"({PDF.stat().st_size / 1e6:.1f} MB, {_fig_no[0]} figures, {_eq_no[0]} equations)")


if __name__ == "__main__":
    build()
