"""Shared vector graphics for the SIGHT figures. Distances are in PDF points."""

from pathlib import Path
from xml.sax.saxutils import escape
import math
import os
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor


def configure(destination):
    """Embed local Arial if provided, otherwise use the standard PDF Helvetica faces."""
    global PIC
    PIC = destination / "pic"
    PIC.mkdir(parents=True, exist_ok=True)
    if os.getenv("SIGHT_FONT_DIR"):
        folder = Path(os.environ["SIGHT_FONT_DIR"])
        names = ["Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf"]
        for font, name in zip("ABI", names):
            fm.registerFont(TTFont(font, str(folder / name)))
    else:
        for font, name in zip("ABI", ["Helvetica", "Helvetica-Bold", "Helvetica-Oblique"]):
            fm.registerFont(fm.Font(font, name, "WinAnsiEncoding"))


W = 178 * 72 / 25.4
INK = "#162B40"
TEXT = "#2A3E51"
LIGHT = "#526478"
AX = "#75889B"
GRID = "#DCE4E9"
DIV = "#C5D1D9"
WHITE = "#FFFFFF"
PALE = "#F0F5F7"
RED = "#CC3D51"
TEAL = "#007E80"
BLUE = "#3065A4"
AMBER = "#D48719"
GREY = "#B7C5D1"
LABEL = 10.5
TITLE = 8.6
AXIS = 7.8
LEG = 7.2
TICK = 6.8
KS = [10, 25, 50, 100, 200, 500]
DBS = {"CTD": "CTD", "DisGeNET": "DisGeNET"}
COL = {
    "MAGMA": "#169880",
    "GWAB": "#8396A9",
    "REGENT": "#64B8D7",
    "HerGePred": "#E89B27",
    "HumanNet": "#92B34B",
    "ToppGene": "#9163B5",
    "RWRH": "#235997",
    "SIGHT": RED,
    "ppi1": "#814F30",
    "ppi2": "#20434E",
}
DNAME = {"HumanNet": "HumanNetv3", "ppi1": "Human-only 1", "ppi2": "Human-only 2"}
METHODS = list(COL)[:8]
TIE = "#B7C5D1"


def mix(a, b, t=0.5):
    return "#" + "".join(
        (
            "%02X" % round(int(a[i : i + 2], 16) * (1 - t) + int(b[i : i + 2], 16) * t)
            for i in (1, 3, 5)
        )
    )


def style(fill, col, w, dash=()):
    d = " ".join(map(str, dash)) if dash else "none"
    return f'''fill="{fill or "none"}" stroke="{col or "none"}" stroke-width="{w}" stroke-dasharray="{d}"'''


def start(name, h, title):
    global svg
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="{W}pt" height="{h}pt" viewBox="0 0 {W} {h}" stroke-linecap="round" stroke-linejoin="round" font-family="Arial, Liberation Sans, sans-serif"><title>{escape(title)}</title>'
    ]
    global c, H, path
    H = h
    path = PIC / (name + ".pdf")
    c = Canvas(str(path), pagesize=(W, H), pageCompression=1, invariant=1, initialFontName="A")
    c.setTitle(title)
    c.setAuthor("SIGHT")
    c.setSubject("UK Biobank gene prioritization")
    c.setLineJoin(1)
    c.setLineCap(1)
    rect(0, 0, W, H, WHITE)


def end():
    c.showPage()
    c.save()
    folder = PIC.parent / "svg"
    folder.mkdir(exist_ok=True)
    (folder / (path.stem + ".svg")).write_text("\n".join(svg + ["</svg>"]), encoding="utf-8")
    print(path.name, round(W, 2), H)


def text(x, y, s, z=LEG, font="A", col=TEXT, anchor="l", ang=0):
    s = str(s)
    w = fm.stringWidth(s, font, z)
    x0 = {"l": 0, "m": -w / 2, "r": -w}[anchor]
    if not ang:
        assert (
            x + x0 >= -0.2 and x + x0 + w <= W + 0.2 and (y > z * 0.37) and (y <= H - z * 0.32)
        ), (path, s, x + x0, x + x0 + w, y, H)
    wt = "bold" if font == "B" else "normal"
    it = "italic" if font == "I" else "normal"
    svg.append(
        f'<text x="{x0:.4f}" y="{0.341 * z:.4f}" transform="translate({x:.4f} {y:.4f}) rotate({-ang})" font-size="{z}" font-weight="{wt}" font-style="{it}" fill="{col}">{escape(s)}</text>'
    )
    c.saveState()
    c.translate(x, H - y)
    c.rotate(ang)
    c.setFont(font, z)
    c.setFillColor(HexColor(col))
    c.drawString(x0, -0.341 * z, s)
    c.restoreState()


def mid(x, y, s, z=LEG, font="A", col=TEXT, ang=0):
    text(x, y, s, z, font, col, "m", ang)


def right(x, y, s, z=LEG, font="A", col=TEXT):
    text(x, y, s, z, font, col, "r")


def stroke(color, w, dash=()):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(w)
    c.setDash(list(dash), 0)


def line(x, y, xx, yy, col=AX, w=0.55, dash=()):
    svg.append(
        f'<line x1="{x:.4f}" y1="{y:.4f}" x2="{xx:.4f}" y2="{yy:.4f}" {style(None, col, w, dash)} />'
    )
    stroke(col, w, dash)
    c.line(x, H - y, xx, H - yy)


def poly(xy, col=AX, w=0.6, fill=None, dash=(), close=False):
    kind = "polygon" if close else "polyline"
    pairs = " ".join((f"{x:.4f},{y:.4f}" for x, y in xy))
    svg.append(f'<{kind} points="{pairs}" {style(fill, col, w, dash)} />')
    p = c.beginPath()
    for i, (x, y) in enumerate(xy):
        (p.lineTo if i else p.moveTo)(x, H - y)
    if close:
        p.close()
    if col:
        stroke(col, w, dash)
    if fill:
        c.setFillColor(HexColor(fill))
    c.drawPath(p, stroke=int(bool(col)), fill=int(bool(fill)))


def rect(x, y, w, h, fill=None, col=None, lw=0.45, r=0):
    if col:
        stroke(col, lw)
    if fill:
        c.setFillColor(HexColor(fill))
    svg.append(
        f'<rect x="{x:.4f}" y="{y:.4f}" width="{w:.4f}" height="{h:.4f}" rx="{r}" {style(fill, col, lw)} />'
    )
    if r:
        c.roundRect(x, H - y - h, w, h, r, stroke=int(bool(col)), fill=int(bool(fill)))
    else:
        c.rect(x, H - y - h, w, h, stroke=int(bool(col)), fill=int(bool(fill)))


def dot(x, y, r, fill, col=None, lw=0.4):
    if col:
        stroke(col, lw)
    if fill:
        c.setFillColor(HexColor(fill))
    svg.append(f'<circle cx="{x:.4f}" cy="{y:.4f}" r="{r}" {style(fill, col, lw)} />')
    c.circle(x, H - y, r, stroke=int(bool(col)), fill=int(bool(fill)))


def letter(x, y, a):
    text(x, y - 0.7, a, LABEL, "B", INK)


def panel(x, y, a, s):
    letter(x, y, a)
    text(x + 14, y, s, TITLE, "B", INK)


def descrow(x, y, labels, cols, gap=12, size=LEG, kind="box", dashes=None):
    offset = 15 if kind == "line" else 10
    lens = [fm.stringWidth(s, "A", size) + offset for s in labels]
    a = x - (sum(lens) + (len(lens) - 1) * gap) * 0.5
    for i, (s, col, w) in enumerate(zip(labels, cols, lens)):
        if kind == "line":
            line(
                a,
                y,
                a + offset - 3.5,
                y,
                col,
                1.5 if s == "SIGHT" else 1.12,
                (dashes or {}).get(s, ()),
            )
        elif kind == "dot":
            dot(a + 3, y, 2.35, col)
        else:
            rect(a, y - 2.85, 6.35, 5.7, col, mix(col, INK, 0.35), 0.32, 0.45)
        text(a + offset, y, s, size, "A", TEXT)
        a += w + gap


def figurekey(y):
    descrow(W / 2 + 4, y, [DNAME.get(m, m) for m in METHODS], [COL[m] for m in METHODS], 12.8)


def getbox(vals):
    """Linear sample quantiles, whiskers at 1.5 IQR and individual outliers."""
    a = sorted(vals)

    def q(p):
        u = (len(a) - 1) * p
        i = int(u)
        return a[i] + (a[i + 1] - a[i]) * (u - i)

    q1, med, q3 = (q(0.25), q(0.5), q(0.75))
    lo = q1 - 1.5 * (q3 - q1)
    hi = q3 + 1.5 * (q3 - q1)
    ins = [u for u in a if lo <= u <= hi]
    return (min(ins), q1, med, q3, max(ins), [u for u in a if not lo <= u <= hi])


def box(x, y, w, vals, col):
    lo, a, m, b, hi, out = getbox(vals)
    dark = mix(col, INK, 0.57)
    line(x, y(lo), x, y(hi), dark, 0.43)
    for u in (lo, hi):
        line(x - w * 0.265, y(u), x + w * 0.265, y(u), dark, 0.45)
    if a < b:
        rect(x - w / 2, y(b), w, y(a) - y(b), mix(col, WHITE, 0.16), dark, 0.42)
    line(x - w / 2, y(m), x + w / 2, y(m), INK, 0.78)
    for u in out:
        dot(x, y(u), 0.71 if w >= 6 else 0.65, dark)


def boxes(d, x, t, w, h, levels, colors, cap, ticks, root=False):
    def y(v):
        return t + h - (h - 2) * (math.sqrt(v / cap) if root else v / cap)

    for u in ticks:
        py = y(u / 100)
        line(x, py, x + w, py, GRID if u else AX, 0.35 if u else 0.55)
        right(x - 4, py, str(u), TICK, "A", LIGHT)
    stride = w / 6
    for i, k in enumerate(KS):
        center = x + (i + 0.5) * stride
        sp = stride * 0.81 / len(levels)
        if i:
            line(x + i * stride, t + 2, x + i * stride, t + h, "#EDF1F4", 0.45)
        for j, level in enumerate(levels):
            vals = d[k, level]
            assert len(vals) == 58 and max(vals) <= cap + 1e-07 and (min(vals) >= 0)
            box(center + sp * (j - (len(levels) - 1) * 0.5), y, sp * 0.84, vals, colors[j])
        mid(center, t + h + 8, k, TICK, "A", TEXT)
    line(x, t + 2, x, t + h, AX, 0.5)


def groups(bars, x, t, w, h, colors, step=10, ylabel=True, scale=60):
    def y(v):
        return t + h - h * v / scale

    stride = w / len(bars)
    pitch = min(10.4, stride * 0.268)
    for v in range(0, scale + 1, step):
        yy = y(v)
        prev = x
        for i, bar in enumerate(bars):
            for j, n in enumerate(bar[1:]):
                u = x + (i + 0.5) * stride + (j - 1) * pitch
                if v and abs(yy - y(n) + 4.2) < 3.05:
                    hw = fm.stringWidth(str(n), "A", TICK) / 2 + 0.62
                    if u - hw > prev:
                        line(prev, yy, u - hw, yy, GRID, 0.36)
                    prev = u + hw
        line(prev, yy, x + w, yy, GRID if v else AX, 0.36 if v else 0.5)
        if ylabel:
            right(x - 4, yy, v, TICK, "A", LIGHT)
    for i, (name, *cnt) in enumerate(bars):
        assert sum(cnt) == 58
        xx = x + (i + 0.5) * stride
        for j, n in enumerate(cnt):
            u = xx + (j - 1) * pitch
            if n:
                rect(u - 0.435 * pitch, y(n), 0.87 * pitch, y(0) - y(n), colors[j])
            mid(u, y(n) - 4.2, n, TICK, "A", TEXT)
        mid(xx, y(0) + 8, name, TICK, "A", TEXT)
