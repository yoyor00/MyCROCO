#!/usr/bin/env python3
"""Reproducible generator for hand-authored schematic SVGs.

Writes SVGs beside the original bitmaps under DOCUMENTATION/source/.
Style: transparent background, generic sans-serif font stack, explicit viewBox,
no embedded rasters/external URLs/scripts. Shapes use solid fills only (no SVG
strokes/patterns) because ImageMagick's built-in SVG renderer (used by Sphinx
imgconverter for the LaTeX build when rsvg-convert is unavailable) does not
render stroke attributes reliably. Verified with check_svg.py --render.
"""
import math
from pathlib import Path
from xml.sax.saxutils import escape

TOOLS_DIR = Path(__file__).resolve().parent
SOURCE = TOOLS_DIR.parent.parent / "source"
FONT = "DejaVu Sans"
BLUE = "#0000ff"
DBLUE = "#2e75b6"
STEEL = "#3d7f9d"
DARK = "#1f4e63"
ORANGE = "#ed7d31"
GRAY = "#7f7f7f"
LGRAY = "#a6a6a6"
BLACK = "#000000"
WHITE = "#ffffff"


def svg(w, h, body):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
        f'width="{w}" height="{h}">\n'
        f'<g font-family="{FONT}">\n{body}\n</g>\n</svg>\n'
    )


def text(x, y, s, size=18, anchor="start", fill=BLACK, style="normal", weight="normal"):
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
        f'fill="{fill}" font-style="{style}" font-weight="{weight}">{escape(s)}</text>'
    )


def rect(x, y, w, h, fill, opacity=None):
    op = f' fill-opacity="{opacity}"' if opacity is not None else ""
    return f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{fill}"{op}/>'


def line(x1, y1, x2, y2, color, width=3):
    # Axis-aligned or arbitrary line as a filled polygon (stroke-free).
    dx, dy = x2 - x1, y2 - y1
    length = math.hypot(dx, dy)
    if length == 0:
        return ""
    nx, ny = -dy / length * width / 2, dx / length * width / 2
    pts = [
        (x1 + nx, y1 + ny), (x2 + nx, y2 + ny),
        (x2 - nx, y2 - ny), (x1 - nx, y1 - ny),
    ]
    d = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
    return f'<polygon points="{d}" fill="{color}"/>'


def rect_outline(x, y, w, h, color, width=4):
    return "\n".join([
        rect(x - width / 2, y - width / 2, w + width, width, color),
        rect(x - width / 2, y + h - width / 2, w + width, width, color),
        rect(x - width / 2, y - width / 2, width, h + width, color),
        rect(x + w - width / 2, y - width / 2, width, h + width, color),
    ])


def ellipse_ring(cx, cy, rx, ry, color, width=2):
    # Filled ring via evenodd path (two ellipse subpaths).
    def ep(rx_, ry_):
        k = 0.5522847498
        return (
            f"M {cx-rx_:.1f} {cy:.1f} "
            f"C {cx-rx_:.1f} {cy-k*ry_:.1f}, {cx-k*rx_:.1f} {cy-ry_:.1f}, {cx:.1f} {cy-ry_:.1f} "
            f"C {cx+k*rx_:.1f} {cy-ry_:.1f}, {cx+rx_:.1f} {cy-k*ry_:.1f}, {cx+rx_:.1f} {cy:.1f} "
            f"C {cx+rx_:.1f} {cy+k*ry_:.1f}, {cx+k*rx_:.1f} {cy+ry_:.1f}, {cx:.1f} {cy+ry_:.1f} "
            f"C {cx-k*rx_:.1f} {cy+ry_:.1f}, {cx-rx_:.1f} {cy+k*ry_:.1f}, {cx-rx_:.1f} {cy:.1f} Z"
        )
    outer = ep(rx, ry)
    inner = ep(max(rx - width, 0.5), max(ry - width, 0.5))
    return f'<path fill-rule="evenodd" fill="{color}" d="{outer} {inner}"/>'


def circle_ring(cx, cy, r, color, width=2, fill=WHITE):
    return "\n".join([
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}"/>',
        ellipse_ring(cx, cy, r, r, color, width),
    ])


def grid(w, h, cols, rows, outer, inner, outer_w=8, inner_w=3, x0=8, y0=8, x1=None, y1=None):
    x1 = w - 8 if x1 is None else x1
    y1 = h - 8 if y1 is None else y1
    out = [rect_outline(x0, y0, x1 - x0, y1 - y0, outer, outer_w)]
    for i in range(1, cols):
        x = x0 + (x1 - x0) * i / cols
        out.append(rect(x - inner_w / 2, y0, inner_w, y1 - y0, inner))
    for j in range(1, rows):
        y = y0 + (y1 - y0) * j / rows
        out.append(rect(x0, y - inner_w / 2, x1 - x0, inner_w, inner))
    return "\n".join(out)


def arrow_poly(pts, fill):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    return f'<polygon points="{d}" fill="{fill}"/>'


def curve_ribbon(points, color, width=5):
    # Approximate a smooth polyline as a chain of filled circles/rects.
    out = []
    for i, (x, y) in enumerate(points):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{width/2:.1f}" fill="{color}"/>')
        if i + 1 < len(points):
            x2, y2 = points[i + 1]
            out.append(line(x, y, x2, y2, color, width))
    return "\n".join(out)


def curve_with_arrow(points, color, width=1.5, head=5):
    out = [curve_ribbon(points, color, width)]
    if len(points) >= 2:
        (x1, y1), (x2, y2) = points[-2], points[-1]
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy) or 1.0
        ux, uy = dx / L, dy / L
        px, py = -uy, ux
        base = (x2 - ux * head, y2 - uy * head)
        out.append(arrow_poly([
            (x2, y2),
            (base[0] + px * head * 0.6, base[1] + py * head * 0.6),
            (base[0] - px * head * 0.6, base[1] - py * head * 0.6),
        ], color))
    return "\n".join(out)


def sample_cubic(p0, p1, p2, p3, n=40):
    pts = []
    for i in range(n + 1):
        t = i / n
        u = 1 - t
        x = u**3 * p0[0] + 3 * u * u * t * p1[0] + 3 * u * t * t * p2[0] + t**3 * p3[0]
        y = u**3 * p0[1] + 3 * u * u * t * p1[1] + 3 * u * t * t * p2[1] + t**3 * p3[1]
        pts.append((x, y))
    return pts


def hatch_rect(x, y, w, h, color, spacing=18, thickness=5):
    """Fill a rectangle with explicit 45-degree hatch polygons (stroke-free)."""
    out = []
    x0, y0, x1, y1 = x, y, x + w, y + h
    c = x0 + y0
    c_end = x1 + y1
    while c <= c_end:
        pts = []
        yy = c - x0
        if y0 <= yy <= y1:
            pts.append((x0, yy))
        yy = c - x1
        if y0 <= yy <= y1:
            pts.append((x1, yy))
        xx = c - y0
        if x0 <= xx <= x1:
            pts.append((xx, y0))
        xx = c - y1
        if x0 <= xx <= x1:
            pts.append((xx, y1))
        uniq = []
        for p in pts:
            if not any(abs(p[0] - q[0]) < 0.5 and abs(p[1] - q[1]) < 0.5 for q in uniq):
                uniq.append(p)
        if len(uniq) >= 2:
            best = max(
                ((uniq[i], uniq[j]) for i in range(len(uniq)) for j in range(i + 1, len(uniq))),
                key=lambda ab: (ab[0][0] - ab[1][0]) ** 2 + (ab[0][1] - ab[1][1]) ** 2,
            )
            out.append(line(best[0][0], best[0][1], best[1][0], best[1][1], color, thickness))
        c += spacing
    return "\n".join(out)


def h_arrow(x1, x2, y, color, width=3, head=9):
    """Horizontal arrow from x1 to x2 with filled head at x2."""
    s = 1 if x2 >= x1 else -1
    shaft_end = x2 - s * head
    out = [line(x1, y, shaft_end, y, color, width)]
    out.append(arrow_poly([
        (x2, y),
        (shaft_end, y - head * 0.6),
        (shaft_end, y + head * 0.6),
    ], color))
    return "\n".join(out)


def v_arrow(x, y1, y2, color, width=3, head=9):
    """Vertical arrow from y1 to y2 with filled head at y2."""
    s = 1 if y2 >= y1 else -1
    shaft_end = y2 - s * head
    out = [line(x, y1, x, shaft_end, color, width)]
    out.append(arrow_poly([
        (x, y2),
        (x - head * 0.6, shaft_end),
        (x + head * 0.6, shaft_end),
    ], color))
    return "\n".join(out)


def dashed_line(x1, y1, x2, y2, color, width=1.5, dash=8, gap=6):
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L == 0:
        return ""
    ux, uy = dx / L, dy / L
    out = []
    t = 0.0
    while t < L:
        t2 = min(t + dash, L)
        out.append(line(x1 + ux * t, y1 + uy * t, x1 + ux * t2, y1 + uy * t2, color, width))
        t += dash + gap
    return "\n".join(out)


def ribbon_arrow(points, width, color, head_len=None, head_width=None):
    """Filled curved block arrow along a centerline polyline."""
    pts = list(points)
    if head_len is None:
        head_len = width * 2.2
    if head_width is None:
        head_width = width * 2.4
    ex, ey = pts[-1]
    acc = 0.0
    base_idx = len(pts) - 1
    bx, by = pts[-1]
    while base_idx > 0:
        x1, y1 = pts[base_idx - 1]
        x2, y2 = pts[base_idx]
        seg = math.hypot(x2 - x1, y2 - y1)
        if acc + seg >= head_len:
            t = (head_len - acc) / seg
            bx, by = x2 + (x1 - x2) * t, y2 + (y1 - y2) * t
            break
        acc += seg
        base_idx -= 1
    else:
        bx, by = pts[0]
    shaft = pts[:base_idx] + [(bx, by)]
    if len(shaft) < 2:
        return ""
    left = []
    right = []
    for i, (x, y) in enumerate(shaft):
        if i == 0:
            nx, ny = shaft[1][0] - x, shaft[1][1] - y
        elif i == len(shaft) - 1:
            nx, ny = x - shaft[i - 1][0], y - shaft[i - 1][1]
        else:
            nx, ny = shaft[i + 1][0] - shaft[i - 1][0], shaft[i + 1][1] - shaft[i - 1][1]
        L = math.hypot(nx, ny) or 1.0
        px, py = -ny / L * width / 2, nx / L * width / 2
        left.append((x + px, y + py))
        right.append((x - px, y - py))
    poly = left + right[::-1]
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in poly)
    out = [f'<polygon points="{d}" fill="{color}"/>']
    hx, hy = ex - bx, ey - by
    HL = math.hypot(hx, hy) or 1.0
    ux, uy = hx / HL, hy / HL
    px, py = -uy * head_width / 2, ux * head_width / 2
    out.append(arrow_poly([(ex, ey), (bx + px, by + py), (bx - px, by - py)], color))
    return "\n".join(out)


def mlabel(x, y, main, sub, size=30, color=BLACK, anchor="middle", italic=True):
    """Math-style label with tight subscript, horizontally anchored as a group."""
    main_w = _measure(main, size, italic)
    sub_size = 0.6 * size
    sub_w = _measure(sub, sub_size)
    total = main_w + 1 + sub_w
    if anchor == "middle":
        start = x - total / 2
    elif anchor == "end":
        start = x - total
    else:
        start = x
    out = text(start, y, main, size, "start", color, style="italic" if italic else "normal")
    out += "\n" + text(start + main_w + 2, y + 0.26 * size, sub, sub_size, "start", color)
    return out


def _char_w(ch, size):
    if ch in "ijl.,;:'|! ":
        return 0.28 * size
    if ch in "mwMW":
        return 0.85 * size
    if ch.isupper():
        return 0.68 * size
    if ch.isdigit():
        return 0.64 * size
    if ch in "()[]{}":
        return 0.39 * size
    if ch in "\u222b":
        return 0.5 * size
    return 0.55 * size


_FONT_CACHE = {}


def _measure(s, size, italic=False):
    """Accurate text width using DejaVuSans via PIL (fallback to estimate)."""
    try:
        from PIL import ImageFont
        key = (size, italic)
        if key not in _FONT_CACHE:
            path = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf" if italic else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
            _FONT_CACHE[key] = ImageFont.truetype(path, int(round(size)))
        return _FONT_CACHE[key].getlength(s)
    except Exception:
        return sum(_char_w(c, size) for c in s)


def overline_label(x, y, s, size=24, color=BLACK, anchor="start", italic=False, bars=()):
    """Text label with explicit overbars over selected character indices."""
    widths = [_measure(ch, size, italic) for ch in s]
    total = sum(widths)
    if anchor == "middle":
        start = x - total / 2
    elif anchor == "end":
        start = x - total
    else:
        start = x
    out = [text(start, y, s, size, "start", color, style="italic" if italic else "normal")]
    cx = start
    for i, ch in enumerate(s):
        wi = widths[i]
        if i in bars:
            out.append(line(cx + 0.04 * size, y - size * 0.82, cx + wi - 0.04 * size, y - size * 0.82,
                            color, max(1.6, size * 0.07)))
        cx += wi
    return "\n".join(out)


def angle_label(x, y, n, size=30, color=BLACK):
    """n nested angle brackets around a central dot, centered at x, baseline y."""
    out = []
    gap = size * 0.55
    w = max(1.8, size * 0.08)
    for k in range(n):
        off = (n - 1 - k) * gap
        lx = x - size * 0.18 - off
        rx = x + size * 0.18 + off
        out.append(line(lx, y - size * 0.42, lx - size * 0.22, y - size * 0.12, color, w))
        out.append(line(lx - size * 0.22, y - size * 0.12, lx, y + size * 0.18, color, w))
        out.append(line(rx, y - size * 0.42, rx + size * 0.22, y - size * 0.12, color, w))
        out.append(line(rx + size * 0.22, y - size * 0.12, rx, y + size * 0.18, color, w))
    out.append(f'<circle cx="{x:.1f}" cy="{y - size * 0.1:.1f}" r="{size * 0.07:.1f}" fill="{color}"/>')
    return "\n".join(out)


def bracket_text(x, y, s, n, size=24, color=BLACK, bars=()):
    """Centered text with n nested angle brackets on each side and optional overbars."""
    w = _measure(s, size)
    out = []
    gap = size * 0.5
    bw = max(1.8, size * 0.08)
    for k in range(n):
        off = w / 2 + size * 0.22 + k * gap
        lx = x - off
        rx = x + off
        out.append(line(lx, y - size * 0.72, lx - size * 0.2, y - size * 0.38, color, bw))
        out.append(line(lx - size * 0.2, y - size * 0.38, lx, y - size * 0.05, color, bw))
        out.append(line(rx, y - size * 0.72, rx + size * 0.2, y - size * 0.38, color, bw))
        out.append(line(rx + size * 0.2, y - size * 0.38, rx, y - size * 0.05, color, bw))
    out.append(overline_label(x, y, s, size, color, anchor="middle", bars=bars))
    return "\n".join(out)


def build():
    out = {}

    # --- Parallel MPI / OpenMP grids -------------------------------------
    out["model/figures/parallel/parallel_mpi.svg"] = svg(810, 511, grid(810, 511, 6, 4, BLUE, BLUE, 14, 7))
    out["model/figures/parallel/parallel_mpi_example1.svg"] = svg(804, 511, grid(804, 511, 2, 4, BLUE, BLUE, 12, 6))
    out["model/figures/parallel/parallel_mpi_example2.svg"] = svg(804, 511, grid(804, 511, 2, 8, BLUE, BLUE, 12, 6))
    out["model/figures/parallel/parallel_openmp_example1.svg"] = svg(402, 256, grid(402, 256, 2, 4, BLUE, BLACK, 9, 3))
    out["model/figures/parallel/parallel_openmp_example2.svg"] = svg(402, 256, grid(402, 256, 2, 8, BLUE, BLACK, 9, 3))

    # parallel_openmp: 6x4 grid, shaded bottom-row third cell, bracket + labels.
    g = grid(630, 407, 6, 4, BLUE, BLACK, 8, 3, x0=95, y0=12, x1=622, y1=347)
    cw = (622 - 95) / 6.0
    ch = (347 - 12) / 4.0
    sx = 95 + 2 * cw
    sy = 12 + 3 * ch
    g += "\n" + rect(sx, sy, cw, ch, "#808080")
    g += "\n" + line(78, 25, 60, 25, BLACK, 3) + line(60, 25, 60, 347, BLACK, 3) + line(60, 347, 78, 347, BLACK, 3)
    g += "\n" + text(6, 397, "Total domain", 20)
    g += "\n" + text(370, 397, "Sub domain", 20)
    g += "\n" + line(350, 347, sx + cw / 2, sy + ch / 2, BLACK, 2)
    out["model/figures/parallel/parallel_openmp.svg"] = svg(630, 407, g)

    # --- grid_adv: 1D Arakawa-C stencil --------------------------------
    b = [rect_outline(15, 55, 1250, 200, "#404040", 2)]
    xs = [15 + i * 1250 / 6.0 for i in range(7)]
    for x in xs:
        b.append(ellipse_ring(x, 155, 10, 98, "#404040", 2))
    labels = ["i-3", "i-2", "i-1", "i", "i+1", "i+2"]
    for i, lab in enumerate(labels):
        cx = 15 + (i + 0.5) * 1250 / 6.0
        b.append(ellipse_ring(cx, 155, 34, 34, "#404040", 2))
        main_w = 22.0
        sub_w = 0.56 * 24 * len(lab)
        start = cx - (main_w + sub_w) / 2.0
        b.append(text(start, 234, "q", 38, "start", style="italic"))
        b.append(text(start + main_w - 2, 245, lab, 24, "start"))
    mid = xs[3]
    b.append(f'<ellipse cx="{mid:.1f}" cy="155" rx="12" ry="95" fill="{ORANGE}"/>')
    # top interfacial value: q-tilde with subscript, centred over the orange face
    main_w = 22.0
    sub_w = 0.56 * 24 * len("i-1/2")
    start = mid - (main_w + sub_w) / 2.0
    b.append(text(start, 34, "q", 38, "start", ORANGE, style="italic"))
    b.append(text(start + main_w - 2, 46, "i-1/2", 24, "start", ORANGE))
    # tilde over the q
    tx = start + main_w / 2.0
    b.append(line(tx - 12, 14, tx - 4, 10, ORANGE, 2.2))
    b.append(line(tx - 4, 10, tx + 4, 14, ORANGE, 2.2))
    b.append(line(tx + 4, 14, tx + 12, 10, ORANGE, 2.2))
    b.append(text(mid - 18, 172, "u", 34, "end", BLACK, style="italic"))
    b.append(text(mid - 14, 183, "i-1/2", 22, "start"))
    out["model/figures/grid_adv.svg"] = svg(1280, 290, "\n".join(b))

    # --- Shortstep timeline --------------------------------------------
    b = [line(8, 140, 486, 140, BLACK, 3), arrow_poly([(478, 132), (492, 140), (478, 148)], BLACK)]
    for i in range(28):
        x = 85 + i * (350.0 / 27)
        b.append(line(x, 112, x, 140, BLACK, 1.5))
    for x in (85, 365):
        b.append(line(x, 70, x, 140, BLACK, 1.5))
    # Curly over-brace pointing up to "Barotropic steps".
    brace_pts = []
    brace_pts += sample_cubic((85, 78), (89, 66), (101, 56), (120, 54), 20)
    brace_pts += sample_cubic((120, 54), (155, 50), (215, 52), (246, 58), 24)
    brace_pts += sample_cubic((246, 58), (255, 59), (263, 54), (267, 44), 16)
    brace_pts += sample_cubic((267, 44), (271, 54), (279, 59), (288, 58), 16)
    brace_pts += sample_cubic((288, 58), (320, 52), (380, 50), (414, 54), 24)
    brace_pts += sample_cubic((414, 54), (433, 56), (445, 66), (450, 78), 20)
    b.append(curve_ribbon(brace_pts, BLACK, 1.8))
    b.append(text(267, 28, "Barotropic steps", 24, "middle"))
    b.append(text(85, 168, "m=0", 20, "middle", style="italic"))
    b.append(text(85, 190, "n", 20, "middle", style="italic"))
    b.append(text(365, 168, "m=M", 20, "middle", style="italic"))
    b.append(text(365, 190, "n+1", 20, "middle", style="italic"))
    b.append(text(450, 168, "m=M*", 20, "middle", style="italic"))
    out["model/figures/Shortstep.svg"] = svg(497, 200, "\n".join(b))

    # --- river_riverposition: land/water grid diagram ------------------
    b = [rect(10, 20, 162, 365, "#d9d9d9"), rect(425, 20, 162, 365, "#d9d9d9")]
    b.append(text(110, 62, "land", 22, "middle"))
    b.append(text(300, 62, "water", 22, "middle"))
    b.append(text(500, 62, "land", 22, "middle"))
    # horizontal grid lines interrupted by the v labels
    for y in (103, 322):
        b.append(line(48, y, 248, y, "#404040", 2))
        b.append(line(348, y, 552, y, "#404040", 2))
    b.append(mlabel(297, 96, "v", "i,j+1", 30))
    b.append(mlabel(297, 322, "v", "i,j", 30))
    b.append(mlabel(295, 225, "\u03c1", "i,j", 32))
    # block arrows (a) right, (b) left
    def block_arrow(x0, x1, cy, shaft_h, head_w, head_h, fill):
        sgn = 1 if x1 > x0 else -1
        xh = x1 - sgn * head_w
        pts = [
            (x0, cy - shaft_h / 2), (xh, cy - shaft_h / 2), (xh, cy - head_h / 2),
            (x1, cy), (xh, cy + head_h / 2), (xh, cy + shaft_h / 2), (x0, cy + shaft_h / 2),
        ]
        return arrow_poly(pts, fill)
    b.append(block_arrow(140, 200, 177, 20, 26, 46, "#5b9bd5"))
    b.append(block_arrow(460, 400, 177, 20, 26, 46, "#5b9bd5"))
    b.append(text(105, 185, "(a)", 22, "middle", "#1f4e79"))
    b.append(text(495, 185, "(b)", 22, "middle", "#1f4e79"))
    b.append(mlabel(178, 222, "u", "i,j", 30))
    b.append(mlabel(392, 222, "u", "i+1,j", 30))
    out["model/figures/river_riverposition.svg"] = svg(600, 396, "\n".join(b))

    # --- Metropolis_3 fish move cross ----------------------------------
    b = [rect_outline(125, 158, 157, 97, BLACK, 2),
         rect_outline(282, 62, 158, 96, BLACK, 2),
         rect_outline(282, 158, 158, 97, BLACK, 2),
         rect_outline(440, 158, 157, 97, BLACK, 2),
         rect_outline(282, 255, 158, 97, BLACK, 2)]
    b += [text(203, 215, "0", 22, "middle"), text(361, 120, "3", 22, "middle"),
          text(518, 215, "2", 22, "middle"), text(361, 313, "1", 22, "middle"),
          text(407, 198, "Pi", 17, "start", "#595959"),
          text(402, 340, "Pj", 17, "start", "#595959"),
          text(490, 325, "Pj > Pi", 17, "start", "#595959"),
          '<ellipse cx="320" cy="208" rx="17" ry="14" fill="#ffd966"/>',
          '<ellipse cx="418" cy="305" rx="17" ry="14" fill="#9900ff"/>',
          '<ellipse cx="530" cy="55" rx="18" ry="14" fill="#ffd966"/>',
          text(560, 62, "initial position of the fish", 18),
          '<ellipse cx="530" cy="100" rx="18" ry="14" fill="#9900ff"/>',
          text(560, 107, "final position of the fish", 18)]
    out["model/figures/foil/Metropolis_3.svg"] = svg(798, 371, "\n".join(b))

    # --- weno5z stencil -------------------------------------------------
    b = []
    axis_y = 566
    b.append(line(12, axis_y, 1180, axis_y, BLACK, 3))
    b.append(arrow_poly([(1178, axis_y - 13), (1222, axis_y), (1178, axis_y + 13)], WHITE))
    b.append(line(1178, axis_y - 13, 1222, axis_y, BLACK, 3))
    b.append(line(1222, axis_y, 1178, axis_y + 13, BLACK, 3))
    b.append(line(1178, axis_y + 13, 1178, axis_y - 13, BLACK, 3))
    nodes = [(193, 80), (397, 260), (608, 337), (807, 154), (1009, 259)]
    subs = ["i-3", "i-2", "i-1", "i", "i+1"]
    # small intermediate ticks
    for x in (88, 300, 504, 708, 909, 1092, 1180):
        b.append(line(x, axis_y - 14, x, axis_y + 14, BLACK, 3))
    for (x, y), lab in zip(nodes, subs):
        b.append(dashed_line(x, y + 14, x, axis_y - 12, BLACK, 1.6, 9, 6))
        b.append(circle_ring(x, y, 13, "#404040", 2))
        # cross on axis
        b.append(line(x - 9, axis_y - 9, x + 9, axis_y + 9, BLACK, 2.5))
        b.append(line(x - 9, axis_y + 9, x + 9, axis_y - 9, BLACK, 2.5))
    # curves
    purple = (sample_cubic((193, 80), (255, 135), (325, 215), (397, 260), 18)
              + sample_cubic((397, 260), (465, 300), (540, 330), (608, 337), 18)
              + sample_cubic((608, 337), (645, 337), (675, 322), (705, 300), 12))
    red = (sample_cubic((397, 260), (470, 305), (540, 334), (608, 337), 18)
           + sample_cubic((608, 337), (655, 325), (690, 275), (705, 266), 14)
           + sample_cubic((705, 266), (740, 235), (775, 185), (807, 154), 14))
    gray = (sample_cubic((608, 337), (650, 295), (680, 245), (705, 225), 14)
            + sample_cubic((705, 225), (740, 195), (775, 160), (807, 154), 14)
            + sample_cubic((807, 154), (860, 168), (925, 215), (1009, 259), 18))
    b.append(curve_ribbon(purple, "#5b2c8d", 5.5))
    b.append(curve_ribbon(red, "#c00000", 5.5))
    b.append(curve_ribbon(gray, "#7f7f7f", 5.5))
    # blue interfacial line, arrows and dots
    xm = 705
    b.append(dashed_line(xm, 145, xm, 600, "#0000ff", 2.2, 9, 6))
    b.append(v_arrow(xm, 130, 178, "#0000ff", 3, 12))
    b.append(v_arrow(xm, 655, 600, "#0000ff", 3, 12))
    for y in (225, 266, 300):
        b.append(f'<circle cx="{xm}" cy="{y}" r="7" fill="#7f7f7f"/>')
    # q labels
    qpos = [(193, 80, 150, 45), (397, 260, 355, 220), (608, 337, 612, 372),
            (807, 154, 797, 100), (1009, 259, 995, 215)]
    for (nx, ny, qx, qy), lab in zip(qpos, subs):
        b.append(mlabel(qx, qy, "q", lab, 38))
    # x labels
    xpos = [(193, 615, "i-3"), (397, 615, "i-2"), (608, 615, "i-1"),
            (807, 615, "i"), (1009, 615, "i+1")]
    for x, y, lab in xpos:
        b.append(mlabel(x, y, "x", lab, 36))
    # blue interfacial labels
    b.append(text(xm - 38, 78, "q", 40, "start", "#0000ff", style="italic"))
    b.append(text(xm + 3, 92, "k-1/2", 25, "start", "#0000ff"))
    # tilde over q
    tx = xm - 22
    b.append(line(tx - 12, 42, tx - 4, 36, "#0000ff", 2.5))
    b.append(line(tx - 4, 36, tx + 4, 42, "#0000ff", 2.5))
    b.append(line(tx + 4, 42, tx + 12, 36, "#0000ff", 2.5))
    b.append(text(xm - 30, 678, "x", 36, "start", "#0000ff", style="italic"))
    b.append(text(xm + 12, 692, "i-1/2", 24, "start", "#0000ff"))
    out["model/figures/weno5z.svg"] = svg(1280, 760, "\n".join(b))

    # --- river_dsrc_qbardir: four masked-cell diagrams + warning -------
    b = [text(480, 110, "qbar dir = 1", 44, "middle"),
         text(480, 178, "Qbar > 0", 42, "middle"),
         text(890, 110, "qbar dir = -1", 44, "middle"),
         text(890, 178, "Qbar < 0", 42, "middle"),
         text(30, 390, "Dsrc = 0", 44, "start"),
         text(30, 720, "Dsrc = 1", 44, "start")]
    line_c = DARK
    hatch_c = STEEL

    def dsrc_grid(vx, hy, x0, x1, y0, y1, shade, arrow):
        s = []
        for x in vx:
            s.append(rect(x - 4, y0, 8, y1 - y0, line_c))
        for y in hy:
            s.append(rect(x0, y - 4, x1 - x0, 8, line_c))
        sx, sy, sw, sh = shade
        s.append(hatch_rect(sx, sy, sw, sh, hatch_c, spacing=17, thickness=6))
        s.append(arrow)
        return "\n".join(s)

    # top-left: source cell left of interface, arrow right
    b.append(dsrc_grid([461, 591], [253, 398], 324, 650, 215, 499,
                       (325, 253, 132, 145),
                       arrow_poly([(423, 308), (478, 308), (478, 293), (507, 323),
                                   (478, 354), (478, 339), (423, 339)], ORANGE)))
    b.append(text(392, 360, "j", 40, "start", "#404040", style="italic"))
    b.append(text(520, 505, "i", 40, "start", "#404040", style="italic"))
    # top-right: source cell right of interface, arrow left
    b.append(dsrc_grid([823, 959], [253, 398], 690, 1040, 215, 499,
                       (826, 253, 130, 145),
                       arrow_poly([(872, 308), (817, 308), (817, 293), (784, 323),
                                   (817, 354), (817, 339), (872, 339)], ORANGE)))
    b.append(text(752, 360, "j", 40, "start", "#404040", style="italic"))
    b.append(text(884, 505, "i", 40, "start", "#404040", style="italic"))
    # bottom-left: source cell below interface, arrow up
    b.append(dsrc_grid([462, 596], [595, 735], 360, 650, 557, 878,
                       (465, 735, 128, 143),
                       arrow_poly([(510, 769), (510, 712), (496, 712), (524, 677),
                                   (552, 712), (538, 712), (538, 769)], ORANGE)))
    b.append(text(388, 690, "j", 40, "start", "#404040", style="italic"))
    b.append(text(520, 862, "i", 40, "start", "#404040", style="italic"))
    # bottom-right: source cell above interface, arrow down
    b.append(dsrc_grid([823, 964], [595, 741], 700, 1050, 557, 878,
                       (826, 598, 136, 140),
                       arrow_poly([(874, 681), (874, 742), (860, 742), (888, 777),
                                   (916, 742), (902, 742), (902, 681)], ORANGE)))
    b.append(text(752, 690, "j", 40, "start", "#404040", style="italic"))
    b.append(text(884, 862, "i", 40, "start", "#404040", style="italic"))
    # warning block
    b.append(text(1290, 220, "WARNINGS :", 48, "start", ORANGE, weight="bold"))
    for i, ln in enumerate(["The cell FROM which the", "flowrate comes MUST be", "MASKED"]):
        b.append(text(1290, 300 + i * 80, ln, 46))
    out["model/figures/river_dsrc_qbardir.svg"] = svg(2194, 908, "\n".join(b))

    # --- river_reducsection: reduced-section grid ----------------------
    W, H = 2222, 810
    b = [rect_outline(31, 13, 2156, 781, DARK, 8)]
    # blue hatching: top band, bottom band, right block
    b.append(hatch_rect(112, 104, 1999, 76, STEEL, spacing=17, thickness=7))
    b.append(hatch_rect(112, 420, 1999, 72, STEEL, spacing=17, thickness=7))
    b.append(hatch_rect(1706, 180, 405, 240, STEEL, spacing=17, thickness=7))
    # orange hatching strips
    for xa, xb in [(443, 687), (704, 938), (955, 1199), (1216, 1444), (1461, 1690)]:
        b.append(hatch_rect(xa, 179, xb - xa, 82, "#e88c45", spacing=16, thickness=7))
        b.append(hatch_rect(xa, 341, xb - xa, 82, "#e88c45", spacing=16, thickness=7))
    # grid lines on top
    b.append(rect(112, 104, 5, 388, DARK))
    b.append(rect(2107, 104, 5, 388, DARK))
    b.append(rect(112, 104, 1999, 5, DARK))
    b.append(rect(112, 488, 1999, 5, DARK))
    b.append(rect(112, 168, 1999, 10, STEEL))
    b.append(rect(112, 425, 1999, 10, STEEL))
    for xc in (178, 434, 695, 946, 1207, 1452, 1698, 1943):
        b.append(rect(xc - 8, 104, 16, 388, STEEL))
    # brackets
    for x1, x2, xc in [(430, 1206, 810), (1235, 1704, 1461)]:
        b.append(rect(x1, 521, 10, 43, BLACK))
        b.append(rect(x2 - 10, 521, 10, 43, BLACK))
        b.append(rect(x1, 553, x2 - x1, 11, BLACK))
        b.append(rect(xc, 553, 14, 37, BLACK))
    b.append(text(376, 685, "Reduc_u = 0.5", 68))
    b.append(text(1158, 685, "Reduc_u = 0.25", 68))
    out["model/figures/river_reducsection.svg"] = svg(W, H, "\n".join(b))

    # --- nesting_timestepping: coarse/fine interpolation ----------------
    b = [line(0, 21, 384, 21, BLACK, 2), line(0, 157, 400, 157, BLACK, 2)]
    b += [circle_ring(392, 21, 8, BLACK, 2), circle_ring(111, 157, 8, BLACK, 2),
          circle_ring(254, 157, 8, BLACK, 2), circle_ring(392, 157, 8, BLACK, 2)]
    curves = [
        ((0, 21), (30, 85), (75, 138), (102, 149)),
        ((0, 21), (95, 80), (175, 133), (245, 151)),
        ((392, 21), (320, 80), (282, 133), (263, 151)),
        ((392, 21), (420, 85), (410, 138), (401, 149)),
    ]
    for p0, p1, p2, p3 in curves:
        b.append(curve_with_arrow(sample_cubic(p0, p1, p2, p3, 24), BLACK, 1.6, 6))
    # dashed update arrow from bottom-right circle up to top-right circle
    dashed = sample_cubic((402, 150), (430, 115), (428, 65), (402, 31), 24)
    for i in range(0, len(dashed) - 1, 2):
        b.append(line(dashed[i][0], dashed[i][1], dashed[i + 1][0], dashed[i + 1][1], BLACK, 1.5))
    b.append(arrow_poly([(400, 29), (395, 40), (407, 37)], BLACK))
    b.append(text(190, 15, "\u0394t0", 15, "middle", style="italic"))
    for x in (60, 200, 335):
        b.append(text(x, 150, "\u0394t1", 15, "middle", style="italic"))
    # legend
    b.append(h_arrow(450, 498, 48, BLACK, 1.6, 7))
    b.append(text(506, 53, "Interpolation", 13))
    for x in range(450, 496, 10):
        b.append(line(x, 110, x + 6, 110, BLACK, 1.6))
    b.append(arrow_poly([(498, 110), (489, 104), (489, 116)], BLACK))
    b.append(text(506, 115, "Update", 13))
    out["model/figures/nesting_timestepping.svg"] = svg(582, 166, "\n".join(b))

    # --- MLD_density / MLD_temperature diagrams -------------------------
    red = "#c00000"
    # MLD_density.svg (454x398)
    b = []
    b.append(line(57, 375, 57, 24, BLACK, 3))
    b.append(arrow_poly([(57, 12), (51, 26), (63, 26)], BLACK))
    b.append(line(57, 56, 286, 56, BLACK, 3))
    b.append(arrow_poly([(298, 56), (284, 50), (284, 62)], BLACK))
    b.append(text(15, 20, "Levels", 20))
    b.append(text(304, 65, "Density", 20))
    for y, lab in [(56, "N"), (112, "N-1"), (169, "N-2"), (226, "N-3"), (285, "N-4")]:
        b.append(line(42, y, 57, y, BLACK, 3))
        b.append(text(35, y + 7, lab, 20, "end"))
    b.append(line(57, 169, 220, 169, "#7f7f7f", 2))
    b.append(line(57, 226, 220, 226, "#7f7f7f", 2))
    # density profile
    pts = [(105, 56), (105, 112)]
    pts += sample_cubic((105, 112), (108, 150), (120, 185), (145, 210), 18)
    pts += sample_cubic((145, 210), (165, 228), (190, 240), (205, 260), 18)
    pts += sample_cubic((205, 260), (225, 285), (228, 320), (228, 390), 18)
    b.append(curve_ribbon(pts, ORANGE, 2.5))
    yy = 56
    while yy < 338:
        b.append(line(120, yy, 120, min(yy + 8, 338), ORANGE, 2))
        yy += 14
    b.append(line(94, 106, 106, 118, BLACK, 2))
    b.append(line(94, 118, 106, 106, BLACK, 2))
    b.append(text(112, 140, "D", 20, style="italic"))
    b.append(text(127, 148, "ref", 14))
    b.append(text(220, 100, "", 10))
    b.append(rect_outline(220, 100, 225, 45, BLACK, 2))
    b.append(text(232, 130, "depth", 20))
    b.append(text(282, 136, "MLD", 14))
    b.append(text(318, 130, "= depth", 20))
    b.append(text(405, 136, "N-2", 14))
    # inequality labels
    b.append(text(225, 165, "D", 20, style="italic"))
    b.append(text(240, 172, "N-2", 14))
    b.append(text(280, 165, "< D", 20, style="italic"))
    b.append(text(312, 172, "ref", 14))
    b.append(text(336, 165, "+ dD", 20))
    b.append(text(378, 172, "threshold", 14))
    b.append(text(225, 230, "D", 20, style="italic"))
    b.append(text(240, 237, "N-3", 14))
    b.append(text(280, 230, "> D", 20, style="italic"))
    b.append(text(312, 237, "ref", 14))
    b.append(text(336, 230, "+ dD", 20))
    b.append(text(378, 237, "threshold", 14))
    # red threshold label
    b.append(text(70, 350, "D", 20, fill=red, style="italic"))
    b.append(text(85, 357, "ref", 14, fill=red))
    b.append(text(103, 350, "+ dD", 20, fill=red))
    b.append(text(145, 357, "threshold", 14, fill=red))
    out["model/figures/MLD_density.svg"] = svg(454, 398, "\n".join(b))

    # MLD_temperature.svg (466x390)
    b = []
    b.append(line(80, 375, 80, 24, BLACK, 3))
    b.append(arrow_poly([(80, 12), (74, 26), (86, 26)], BLACK))
    b.append(line(80, 53, 238, 53, BLACK, 3))
    b.append(arrow_poly([(250, 53), (236, 47), (236, 59)], BLACK))
    b.append(text(15, 20, "Levels", 20))
    b.append(text(255, 65, "Temperature", 20))
    for y, lab in [(53, "N"), (109, "N-1"), (166, "N-2"), (223, "N-3"), (282, "N-4")]:
        b.append(line(65, y, 80, y, BLACK, 3))
        b.append(text(58, y + 7, lab, 20, "end"))
    b.append(line(80, 223, 230, 223, "#7f7f7f", 2))
    b.append(line(80, 282, 230, 282, "#7f7f7f", 2))
    # temperature profile
    pts = [(205, 53), (205, 140)]
    pts += sample_cubic((205, 140), (204, 180), (195, 215), (175, 240), 18)
    pts += sample_cubic((175, 240), (160, 260), (145, 275), (135, 295), 18)
    pts += sample_cubic((135, 295), (120, 320), (112, 345), (110, 375), 18)
    b.append(curve_ribbon(pts, ORANGE, 2.5))
    yy = 53
    while yy < 330:
        b.append(line(190, yy, 190, min(yy + 8, 330), ORANGE, 2))
        yy += 14
    b.append(line(199, 103, 211, 115, BLACK, 2))
    b.append(line(199, 115, 211, 103, BLACK, 2))
    b.append(text(218, 136, "T", 20, style="italic"))
    b.append(text(233, 144, "ref", 14))
    b.append(rect_outline(230, 158, 225, 45, BLACK, 2))
    b.append(text(242, 188, "depth", 20))
    b.append(text(292, 194, "MLD", 14))
    b.append(text(328, 188, "= depth", 20))
    b.append(text(415, 194, "N-3", 14))
    b.append(text(235, 216, "T", 20, style="italic"))
    b.append(text(250, 223, "N-3", 14))
    b.append(text(290, 216, "> T", 20, style="italic"))
    b.append(text(322, 223, "ref", 14))
    b.append(text(346, 216, "- dT", 20))
    b.append(text(388, 223, "threshold", 14))
    b.append(text(235, 275, "T", 20, style="italic"))
    b.append(text(250, 282, "N-4", 14))
    b.append(text(290, 275, "< T", 20, style="italic"))
    b.append(text(322, 282, "ref", 14))
    b.append(text(346, 275, "- dT", 20))
    b.append(text(388, 282, "threshold", 14))
    b.append(text(150, 350, "T", 20, fill=red, style="italic"))
    b.append(text(165, 357, "ref", 14, fill=red))
    b.append(text(183, 350, "- dT", 20, fill=red))
    b.append(text(225, 357, "threshold", 14, fill=red))
    out["model/figures/MLD_temperature.svg"] = svg(466, 390, "\n".join(b))


    # --- filters: clean two-panel bar plot -------------------------------
    b = []
    b.append(rect(5, 4, 627, 252, "#dedede"))
    b.append(rect(649, 4, 627, 252, "#dedede"))
    # axes
    b.append(line(21, 4, 21, 212, BLACK, 2))
    b.append(line(21, 212, 631, 212, BLACK, 2))
    b.append(line(669, 4, 669, 212, BLACK, 2))
    b.append(line(669, 212, 1276, 212, BLACK, 2))
    for x in (431, 613):
        b.append(line(x, 212, x, 218, BLACK, 2))
    for x in (1080, 1245):
        b.append(line(x, 212, x, 218, BLACK, 2))
    # left bars: (x0, x1, top, bottom)
    left_bars = [
        (31, 44, 212, 217), (48, 61, 212, 219), (65, 78, 212, 220),
        (82, 95, 212, 219), (99, 112, 212, 215), (116, 129, 209, 212),
        (129, 143, 208, 212), (146, 159, 202, 212), (163, 176, 195, 212),
        (179, 192, 187, 212), (196, 208, 178, 212), (212, 225, 168, 212),
        (228, 241, 158, 212), (244, 258, 146, 212), (261, 274, 134, 212),
        (278, 290, 121, 212), (294, 307, 108, 212), (310, 323, 94, 212),
        (327, 340, 80, 212), (343, 356, 67, 212), (359, 372, 54, 212),
        (376, 388, 42, 212), (392, 405, 31, 212), (408, 421, 22, 212),
        (424, 438, 15, 212), (441, 454, 10, 212), (457, 471, 8, 212),
        (474, 487, 11, 212), (490, 503, 17, 212), (506, 520, 30, 212),
        (523, 536, 48, 212), (540, 552, 74, 212), (556, 568, 109, 212),
        (572, 585, 154, 212), (588, 601, 209, 212),
    ]
    right_bars = [
        (679, 692, 83), (696, 709, 83), (713, 725, 83), (728, 742, 83),
        (745, 758, 82), (762, 774, 82), (778, 791, 82), (795, 807, 82),
        (811, 824, 82), (827, 840, 84), (843, 856, 85), (860, 873, 86),
        (876, 889, 88), (893, 906, 91), (909, 922, 93), (925, 938, 96),
        (942, 955, 100), (958, 971, 105), (975, 987, 109), (991, 1004, 114),
        (1008, 1020, 120), (1024, 1036, 127), (1040, 1053, 134), (1056, 1069, 141),
        (1072, 1086, 149), (1089, 1102, 157), (1105, 1118, 165), (1122, 1135, 172),
        (1138, 1151, 181), (1154, 1168, 189), (1171, 1184, 197), (1188, 1200, 203),
        (1204, 1216, 208),
    ]
    for x0, x1, top, bot in left_bars:
        b.append(rect(x0, top, x1 - x0 + 1, bot - top, "#4d4d4d"))
        b.append(rect(x0 + 1, top + 1, max(1, x1 - x0 - 1), max(1, bot - top - 2), "#999999"))
    for x0, x1, top in right_bars:
        b.append(rect(x0, top, x1 - x0 + 1, 212 - top, "#4d4d4d"))
        b.append(rect(x0 + 1, top + 1, max(1, x1 - x0 - 1), max(1, 212 - top - 2), "#e89294"))
    # angle-bracket expectation symbols (drawn as lines; font may lack glyphs)
    b.append(line(338, 6, 324, 24, BLACK, 2.5))
    b.append(line(324, 24, 338, 42, BLACK, 2.5))
    b.append(line(378, 6, 392, 24, BLACK, 2.5))
    b.append(line(392, 24, 378, 42, BLACK, 2.5))
    b.append(f'<circle cx="358" cy="25" r="3" fill="{BLACK}"/>')
    b.append(line(985, 54, 978, 68, BLACK, 2))
    b.append(line(978, 68, 985, 82, BLACK, 2))
    b.append(line(992, 56, 986, 68, BLACK, 2))
    b.append(line(986, 68, 992, 80, BLACK, 2))
    b.append(line(1017, 54, 1024, 68, BLACK, 2))
    b.append(line(1024, 68, 1017, 82, BLACK, 2))
    b.append(line(1010, 56, 1016, 68, BLACK, 2))
    b.append(line(1016, 68, 1010, 80, BLACK, 2))
    b.append(f'<circle cx="1001" cy="68" r="2.5" fill="{BLACK}"/>')
    b.append(text(24, 244, "m=0", 20, "middle", style="italic"))
    b.append(text(431, 244, "m=M", 20, "middle", style="italic"))
    b.append(text(613, 244, "m=M*", 20, "middle", style="italic"))
    b.append(text(671, 244, "m=0", 20, "middle", style="italic"))
    b.append(text(1080, 244, "m=M", 20, "middle", style="italic"))
    b.append(text(1245, 244, "m=M*", 20, "middle", style="italic"))
    out["model/figures/filters.svg"] = svg(1280, 261, "\n".join(b))


    # --- MUSTANG flocmod Figure_01: discrete class redistribution -------
    b = []
    # axis with dashed/solid sections and class ticks
    for xa, xb in [(0, 7), (12, 18), (24, 30), (36, 38)]:
        b.append(line(xa, 190, xb, 190, BLACK, 2))
    for xa, xb in [(42, 188), (239, 385), (435, 701)]:
        b.append(line(xa, 190, xb, 190, BLACK, 2))
    for xa, xb in [(194, 200), (206, 212), (218, 224), (229, 232),
                   (391, 397), (402, 408), (414, 420), (426, 429),
                   (706, 712), (718, 724), (730, 736), (742, 744)]:
        b.append(line(xa, 190, xb, 190, BLACK, 2))
    for x in (114, 312, 508, 628):
        b.append(line(x, 170, x, 210, BLACK, 2))
    # floc silhouettes
    for pts in [
        [(100, 112), (108, 105), (115, 112), (112, 120), (120, 128), (124, 136),
         (114, 140), (104, 136), (100, 128), (102, 120)],
        [(292, 118), (298, 106), (310, 102), (322, 108), (330, 120), (336, 130),
         (330, 142), (318, 150), (305, 148), (294, 140), (288, 128)],
        [(445, 42), (456, 30), (470, 28), (482, 36), (488, 48), (492, 60),
         (485, 72), (472, 80), (456, 82), (444, 74), (438, 62), (440, 50)],
    ]:
        b.append(arrow_poly(pts, BLACK))
    # curved arrows
    a1 = sample_cubic((122, 108), (170, 50), (300, 35), (420, 42), 30)
    b.append(curve_with_arrow(a1, BLACK, 1.8, 7))
    a2 = sample_cubic((312, 100), (350, 70), (380, 55), (425, 48), 24)
    b.append(curve_with_arrow(a2, BLACK, 1.8, 7))
    a3 = sample_cubic((485, 72), (540, 85), (560, 105), (560, 135), 24)
    b.append(curve_with_arrow(a3, BLACK, 1.8, 7))
    a4 = sample_cubic((555, 140), (540, 150), (520, 160), (512, 178), 18)
    b.append(curve_with_arrow(a4, BLACK, 1.8, 7))
    a5 = sample_cubic((565, 140), (590, 150), (610, 160), (620, 178), 18)
    b.append(curve_with_arrow(a5, BLACK, 1.8, 7))
    # labels
    b.append(text(465, 18, "m(i)+m(j)", 20, "middle"))
    # left formula
    b.append(text(315, 168, "(m(i)+m(j))*", 12, "start"))
    b.append(text(443, 157, "m(i)+m(j)-m(k)", 12, "middle"))
    b.append(line(396, 163, 490, 163, BLACK, 1.3))
    b.append(text(443, 179, "m(k+1)-m(k)", 12, "middle"))
    # right formula
    b.append(text(622, 168, "(m(i)+m(j))*", 9, "start"))
    b.append(text(742, 156, "m(k+1)-m(i)+m(j)", 9, "middle"))
    b.append(line(700, 162, 792, 162, BLACK, 1.1))
    b.append(text(746, 178, "m(k+1)-m(k)", 9, "middle"))
    for cx, name, d, v, m in [
        (110, "class i", "D(i)", "V(i)", "m(i)"),
        (310, "class j", "D(j)", "V(j)", "m(j)"),
        (508, "class k", "D(k)", "V(k)", "m(k)"),
        (628, "class k+1", "D(k+1)", "V(k+1)", "m(k+1)"),
    ]:
        b.append(text(cx, 220, name, 20, "middle"))
        b.append(text(cx, 242, d, 20, "middle"))
        b.append(text(cx, 264, v, 20, "middle"))
        b.append(text(cx, 286, m, 20, "middle"))
    out["model/figures/mustang/flocmod/Figure_01.svg"] = svg(793, 304, "\n".join(b))


    # --- MUSTANG flocmod Figure_02: fractal approach ---------------------
    b = []
    b.append(text(107, 24, "Real floc", 20, "middle"))
    b.append(text(370, 16, "Real floc diameter", 20, "middle"))
    b.append(text(370, 42, "(Fractal approach)", 20, "middle"))
    # Dp double arrow
    b.append(text(160, 88, "D", 16, "start"))
    b.append(text(171, 96, "p", 11, "start"))
    b.append(line(144, 102, 178, 102, BLACK, 2))
    b.append(arrow_poly([(140, 102), (150, 97), (150, 107)], BLACK))
    b.append(arrow_poly([(182, 102), (172, 97), (172, 107)], BLACK))
    # D double arrow
    b.append(text(357, 82, "D", 16, "middle"))
    b.append(line(270, 102, 440, 102, BLACK, 2))
    b.append(arrow_poly([(265, 102), (276, 96), (276, 108)], BLACK))
    b.append(arrow_poly([(445, 102), (434, 96), (434, 108)], BLACK))
    # left cluster of primary-particle circles
    r = 19
    for cx, cy in [
        (78, 148), (112, 133), (83, 181), (113, 167), (140, 178), (163, 168),
        (148, 200), (177, 210), (92, 214), (150, 233), (95, 238), (35, 230),
        (62, 225), (85, 255), (135, 258), (160, 255), (95, 278),
    ]:
        b.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="white"/>')
        b.append(ellipse_ring(cx, cy, r, r, BLACK, 2))
    # right: light gray primary circles inside big floc
    for cx, cy in [
        (340, 150), (300, 162), (325, 185), (385, 165), (410, 180),
        (370, 200), (345, 215), (330, 240), (405, 245), (270, 250),
        (300, 245), (355, 265), (380, 285), (295, 285), (340, 300),
        (430, 270), (415, 215), (390, 240), (312, 212), (368, 168),
    ]:
        b.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="white"/>')
        b.append(ellipse_ring(cx, cy, r, r, "#c8c8c8", 2))
    # big floc outline
    b.append(ellipse_ring(357, 220, 90, 90, BLACK, 2.5))
    # bottom-left legend
    b.append(text(20, 362, "N number of primary particles D", 15, "start"))
    b.append(text(239, 369, "p", 10, "start"))
    b.append(text(20, 378, "Mass M", 15, "start"))
    b.append(text(20, 394, "Volume V", 15, "start"))
    b.append(text(20, 410, "Diameter D", 15, "start"))
    b.append(text(20, 426, "Fractal dimension nf", 15, "start"))
    # bottom-right formulas
    b.append(text(295, 362, "N=(D/D", 15, "start"))
    b.append(text(366, 369, "p", 10, "start"))
    b.append(text(373, 362, ")", 15, "start"))
    b.append(text(381, 353, "nf", 10, "start"))
    b.append(text(295, 390, "M=\u03c1", 15, "start"))
    b.append(text(327, 397, "s", 10, "start"))
    b.append(text(334, 390, " \u03c0/6 D", 15, "start"))
    b.append(text(398, 397, "p", 10, "start"))
    b.append(text(405, 383, "3", 10, "start"))
    b.append(text(413, 390, " (D/D", 15, "start"))
    b.append(text(459, 397, "p", 10, "start"))
    b.append(text(466, 390, ")", 15, "start"))
    b.append(text(474, 381, "nf", 10, "start"))
    b.append(text(295, 418, "\u03c1-\u03c1", 15, "start"))
    b.append(text(337, 425, "w", 10, "start"))
    b.append(text(345, 418, "=(\u03c1", 15, "start"))
    b.append(text(381, 425, "s", 10, "start"))
    b.append(text(388, 418, "-\u03c1", 15, "start"))
    b.append(text(409, 425, "w", 10, "start"))
    b.append(text(417, 418, ") (D", 15, "start"))
    b.append(text(447, 425, "p", 10, "start"))
    b.append(text(454, 418, "/D)", 15, "start"))
    b.append(text(483, 409, "3-nf", 10, "start"))
    out["model/figures/mustang/flocmod/Figure_02.svg"] = svg(491, 429, "\n".join(b))

    return out


def main():
    outputs = build()
    for rel, content in outputs.items():
        path = SOURCE / rel
        path.write_text(content, encoding="utf-8")
        print(f"wrote {path.relative_to(SOURCE)}")
    print(f"{len(outputs)} SVG(s) written")


if __name__ == "__main__":
    main()
