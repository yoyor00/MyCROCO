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


def curve_with_arrow(points, color, width=1.5, head=5, half_w=None):
    pts = list(points)
    if len(pts) < 2:
        return ""
    if half_w is None:
        half_w = head * 0.5
    ex, ey = pts[-1]
    acc = 0.0
    base_idx = len(pts) - 1
    bx, by = pts[0]
    while base_idx > 0:
        x1, y1 = pts[base_idx - 1]
        x2, y2 = pts[base_idx]
        seg = math.hypot(x2 - x1, y2 - y1)
        if acc + seg >= head:
            t = (head - acc) / seg
            bx, by = x2 + (x1 - x2) * t, y2 + (y1 - y2) * t
            break
        acc += seg
        base_idx -= 1
    shaft = pts[:base_idx] + [(bx, by)]
    out = [curve_ribbon(shaft, color, width)]
    dx, dy = ex - bx, ey - by
    L = math.hypot(dx, dy) or 1.0
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    out.append(arrow_poly([(ex, ey), (bx + px * half_w, by + py * half_w),
                           (bx - px * half_w, by - py * half_w)], color))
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


def rich_text(x, y, parts, size=15, color=BLACK, italic=False):
    """Sequential text with sub/superscript parts. parts: (text, kind) tuples
    where kind is 'n' (normal), 'sub', 'sup' or 'sp' (small space)."""
    cx = x
    out = []
    for txt, kind in parts:
        if kind == "n":
            out.append(text(cx, y, txt, size, "start", color, style="italic" if italic else "normal"))
            cx += _measure(txt, size, italic)
        elif kind == "sub":
            sz = size * 0.68
            out.append(text(cx, y + size * 0.30, txt, sz, "start", color))
            cx += _measure(txt, sz)
        elif kind == "sup":
            sz = size * 0.68
            out.append(text(cx, y - size * 0.35, txt, sz, "start", color))
            cx += _measure(txt, sz)
        elif kind == "sp":
            cx += size * 0.25
    return "\n".join(out)


def rotated_text(x, y, s, size=20, angle=-90, color=BLACK, anchor="middle"):
    # ImageMagick's SVG renderer ignores rotate() on <text>; use a rotated group.
    return (
        f'<g transform="translate({x:.1f},{y:.1f}) rotate({angle})">'
        f'<text x="0" y="0" font-size="{size}" text-anchor="{anchor}" '
        f'fill="{color}">{escape(s)}</text></g>'
    )


def block_arrow_h(x0, x1, cy, shaft_h, head_w, head_h, fill):
    sgn = 1 if x1 > x0 else -1
    xh = x1 - sgn * head_w
    pts = [
        (x0, cy - shaft_h / 2), (xh, cy - shaft_h / 2), (xh, cy - head_h / 2),
        (x1, cy), (xh, cy + head_h / 2), (xh, cy + shaft_h / 2), (x0, cy + shaft_h / 2),
    ]
    return arrow_poly(pts, fill)



_MATH_FONT_CACHE = {}


def _math_font(size, italic):
    from PIL import ImageFont
    key = (round(size, 1), italic)
    if key not in _MATH_FONT_CACHE:
        path = "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Italic.ttf" if italic else "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"
        _MATH_FONT_CACHE[key] = ImageFont.truetype(path, int(round(size)))
    return _MATH_FONT_CACHE[key]


def math_text(x, y, tokens, size=15, color=BLACK):
    """LaTeX-like math layout: serif italic variables, upright operators,
    tight sub/superscripts. tokens: (kind, text); kind in n,i,subi,subn,supi,supn,sp."""
    cx = x
    out = []
    for token in tokens:
        kind = token[0]
        if kind == "sp":
            cx += size * float(token[1])
            continue
        if kind == "subsup":
            _, sub, sup, sub_i, sup_i = token
            sz = size * 0.68
            cxs = cx
            cxp = cx + size * 0.05
            sub_w = _math_font(sz, sub_i).getlength(sub)
            sup_w = _math_font(sz, sup_i).getlength(sup)
            for txt, italic, px, dy in ((sub, sub_i, cxs, size * 0.28), (sup, sup_i, cxp, -size * 0.40)):
                style = "italic" if italic else "normal"
                out.append(
                    f'<text x="{px:.1f}" y="{y + dy:.1f}" font-size="{sz:.1f}" '
                    f'font-family="DejaVu Serif" font-style="{style}" fill="{color}">{escape(txt)}</text>'
                )
            cx += max(sub_w, sup_w + size * 0.05)
            continue
        txt = token[1]
        italic = kind in ("i", "subi", "supi")
        if kind in ("subi", "subn"):
            sz = size * 0.68
            dy = size * 0.28
        elif kind in ("supi", "supn"):
            sz = size * 0.68
            dy = -size * 0.40
        else:
            sz = size
            dy = 0.0
        family = "DejaVu Serif"
        style = "italic" if italic else "normal"
        out.append(
            f'<text x="{cx:.1f}" y="{y + dy:.1f}" font-size="{sz:.1f}" '
            f'font-family="{family}" font-style="{style}" fill="{color}">{escape(txt)}</text>'
        )
        cx += _math_font(sz, italic).getlength(txt)
    return "\n".join(out)


def build():
    out = {}

    # --- Parallel MPI / OpenMP grids -------------------------------------
    out["model/figures/parallel/parallel_mpi.svg"] = svg(810, 511, grid(810, 511, 6, 4, BLUE, BLUE, 14, 7))
    out["model/figures/parallel/parallel_mpi_example1.svg"] = svg(804, 511, grid(804, 511, 2, 4, BLUE, BLUE, 12, 6))
    out["model/figures/parallel/parallel_mpi_example2.svg"] = svg(804, 511, grid(804, 511, 2, 8, BLUE, BLUE, 12, 6))
    out["model/figures/parallel/parallel_openmp_example1.svg"] = svg(402, 256, grid(402, 256, 2, 4, BLUE, BLACK, 9, 3))
    out["model/figures/parallel/parallel_openmp_example2.svg"] = svg(402, 256, grid(402, 256, 2, 8, BLUE, BLACK, 9, 3))

    # parallel_openmp: 6x4 grid, shaded bottom-row third cell, curly brace + labels.
    gx0, gy0, gx1, gy1 = 99, 12, 625, 344
    cw = (gx1 - gx0) / 6.0
    ch = (gy1 - gy0) / 4.0
    sx = gx0 + 2 * cw
    sy = gy0 + 3 * ch
    # rotated label must come before other elements for ImageMagick's SVG renderer;
    # the gray sub-domain cell goes behind the grid lines and borders.
    g = rotated_text(18, 180, "Total domain", 20, -90)
    g += "\n" + rect(sx, sy, cw, ch, "#808080")
    g += "\n" + grid(630, 407, 6, 4, BLUE, BLACK, 8, 3, x0=gx0, y0=gy0, x1=gx1, y1=gy1)
    # smooth curly bracket left of the grid (hooks + vertical + centre cusp)
    brace = []
    brace += sample_cubic((78, 4), (65, 4), (57, 11), (57, 24), 14)
    brace += [(57, 164)]
    brace += sample_cubic((57, 164), (57, 172), (51, 176), (42, 178), 12)
    brace += sample_cubic((42, 178), (51, 180), (57, 184), (57, 192), 12)
    brace += [(57, 332)]
    brace += sample_cubic((57, 332), (57, 345), (65, 352), (78, 352), 14)
    g += "\n" + curve_ribbon(brace, BLACK, 3)
    g += "\n" + text(384, 397, "Sub domain", 20)
    # arrow from "Sub domain" label into the gray cell
    g += "\n" + line(388, 380, 333, 322, BLACK, 1.6)
    dx, dy = 326 - 388, 315 - 380
    L = math.hypot(dx, dy)
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    bx, by = 326 - ux * 13, 315 - uy * 13
    g += "\n" + arrow_poly([(326, 315), (bx + px * 5, by + py * 5), (bx - px * 5, by - py * 5)], BLACK)
    out["model/figures/parallel/parallel_openmp.svg"] = svg(630, 407, g)

    # --- grid_adv: 1D Arakawa-C stencil --------------------------------
    # horizontal box lines only: the left/right boundary ellipses must not
    # have a vertical line running through their centre
    b = [line(15, 55, 1265, 55, "#404040", 2), line(15, 255, 1265, 255, "#404040", 2)]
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
    b = []
    # axis with open arrowhead
    b.append(line(2, 120, 480, 120, BLACK, 2.5))
    b.append(line(478, 112, 492, 120, BLACK, 2.5))
    b.append(line(492, 120, 478, 128, BLACK, 2.5))
    # 36 ticks from m=0 to m=M* (x=82..432, spacing 10)
    for i in range(36):
        x = 82 + i * 10
        b.append(line(x, 100, x, 120, BLACK, 1.4))
    # taller vertical lines at m=0 and m=M (extend below the axis)
    for x in (82, 362):
        b.append(line(x, 70, x, 139, BLACK, 1.8))
    # curly over-brace pointing up to "Barotropic steps"
    brace_pts = []
    brace_pts += sample_cubic((82, 90), (88, 74), (110, 63), (140, 60), 20)
    brace_pts += sample_cubic((140, 60), (160, 58), (182, 61), (202, 65), 20)
    brace_pts += sample_cubic((202, 65), (222, 64), (245, 56), (257, 47), 18)
    brace_pts += sample_cubic((257, 47), (269, 56), (292, 63), (312, 65), 18)
    brace_pts += sample_cubic((312, 65), (330, 64), (360, 58), (382, 61), 20)
    brace_pts += sample_cubic((382, 61), (408, 62), (426, 74), (432, 93), 20)
    b.append(curve_ribbon(brace_pts, BLACK, 1.6))
    b.append(text(257, 36, "Barotropic steps", 24, "middle"))
    b.append(text(82, 158, "m=0", 20, "middle", style="italic"))
    b.append(text(82, 180, "n", 20, "middle", style="italic"))
    b.append(text(372, 158, "m=M", 20, "middle", style="italic"))
    b.append(text(372, 180, "n+1", 20, "middle", style="italic"))
    b.append(text(431, 158, "m=M*", 20, "middle", style="italic"))
    out["model/figures/Shortstep.svg"] = svg(497, 200, "\n".join(b))

    # --- river_riverposition: land/water grid diagram ------------------
    b = [rect(10, 15, 164, 359, "#d9d9d9"), rect(422, 15, 165, 359, "#d9d9d9")]
    # vertical separating lines at the land/water boundaries
    b.append(line(175.5, 15, 175.5, 374, "#404040", 1.8))
    b.append(line(420.5, 15, 420.5, 374, "#404040", 1.8))
    b.append(text(121, 64, "land", 18, "middle"))
    b.append(text(301, 64, "water", 18, "middle"))
    b.append(text(478, 64, "land", 18, "middle"))
    # horizontal grid lines interrupted by the v labels
    for y in (97.5, 319.5):
        b.append(line(48, y, 262, y, "#404040", 1.8))
        b.append(line(339, y, 553, y, "#404040", 1.8))
    b.append(rich_text(278, 106, [("v", "n"), ("i,j+1", "sub")], 28, italic=True))
    b.append(rich_text(278, 327, [("v", "n"), ("i,j", "sub")], 28, italic=True))
    b.append(rich_text(281, 220, [("\u03c1", "n"), ("i,j", "sub")], 26, italic=True))
    b.append(block_arrow_h(138, 197, 182, 18, 17, 31, "#5b9bd5"))
    b.append(block_arrow_h(460, 400, 180.5, 17, 18, 31, "#5b9bd5"))
    b.append(text(104, 190, "(a)", 18, "start", "#1f4e79"))
    b.append(text(471, 190, "(b)", 18, "start", "#1f4e79"))
    b.append(rich_text(169, 220, [("u", "n"), ("i,j", "sub")], 26, italic=True))
    b.append(rich_text(395, 220, [("u", "n"), ("i+1,j", "sub")], 26, italic=True))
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
          text(560, 62, "Initial position of the fish", 18),
          '<ellipse cx="530" cy="100" rx="18" ry="14" fill="#9900ff"/>',
          text(560, 107, "Final position of the fish", 18)]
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
    # horizontal curly braces under the reduced-section groups
    def h_brace(x1, x2, y_top, y_bar, xc, y_cusp, width=10):
        pts = []
        pts += sample_cubic((x1, y_top), (x1, y_bar - 9), (x1 + 5, y_bar), (x1 + 14, y_bar), 10)
        pts += [(xc - 12, y_bar)]
        pts += sample_cubic((xc - 12, y_bar), (xc - 4, y_bar), (xc - 2, y_bar + 4), (xc - 1, y_bar + 9), 8)
        pts += [(xc, y_cusp)]
        pts += [(xc + 1, y_bar + 9)]
        pts += sample_cubic((xc + 2, y_bar + 4), (xc + 4, y_bar), (xc + 12, y_bar), (xc + 14, y_bar), 8)
        pts += [(x2 - 14, y_bar)]
        pts += sample_cubic((x2 - 14, y_bar), (x2 - 5, y_bar), (x2, y_bar - 9), (x2, y_top), 10)
        b.append(curve_ribbon(pts, BLACK, width))
    h_brace(435, 1201, 521, 559, 818, 604, 10)
    h_brace(1238, 1697, 528, 563, 1468, 607, 10)
    b.append(text(376, 685, "Reduc_u = 0.5", 68))
    b.append(text(1158, 685, "Reduc_u = 0.25", 68))
    out["model/figures/river_reducsection.svg"] = svg(W, H, "\n".join(b))

    # --- nesting_timestepping: coarse/fine interpolation ----------------
    b = [line(0, 21, 384, 21, BLACK, 2), line(0, 157, 400, 157, BLACK, 2)]
    b += [circle_ring(392, 21, 8, BLACK, 2), circle_ring(111, 157, 8, BLACK, 2),
          circle_ring(254, 157, 8, BLACK, 2), circle_ring(392, 157, 8, BLACK, 2)]
    curves = [
        ((0, 21), (20, 95), (65, 140), (105, 150)),
        ((0, 21), (75, 75), (175, 133), (247, 151)),
        ((384, 23), (300, 55), (165, 118), (118, 150)),
        ((384, 23), (350, 60), (300, 118), (262, 151)),
    ]
    for p0, p1, p2, p3 in curves:
        b.append(curve_with_arrow(sample_cubic(p0, p1, p2, p3, 26), BLACK, 1.6, 7))
    # dashed update arrow from bottom-right circle up to top-right circle
    dashed = sample_cubic((393, 149), (428, 112), (428, 62), (400, 29), 26)
    for i in range(0, len(dashed) - 1, 2):
        b.append(line(dashed[i][0], dashed[i][1], dashed[i + 1][0], dashed[i + 1][1], BLACK, 1.5))
    (x1, y1), (x2, y2) = dashed[-2], dashed[-1]
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy) or 1.0
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    bx, by = x2 - ux * 9, y2 - uy * 9
    b.append(arrow_poly([(x2, y2), (bx + px * 4.5, by + py * 4.5), (bx - px * 4.5, by - py * 4.5)], BLACK))
    b.append(text(190, 15, "\u0394t0", 15, "middle", style="italic"))
    for x in (60, 200, 335):
        b.append(text(x, 150, "\u0394t1", 15, "middle", style="italic"))
    # legend (keep text fully inside the 582-px canvas)
    lsize = 13
    lw = max(_measure("Interpolation", lsize), _measure("Update", lsize))
    tx = 582 - 10 - lw
    ax1 = tx - 8
    ax0 = ax1 - 48
    b.append(h_arrow(ax0, ax1, 48, BLACK, 1.6, 7))
    b.append(text(tx, 53, "Interpolation", lsize))
    for x in range(int(ax0), int(ax1) - 2, 10):
        b.append(line(x, 110, min(x + 6, ax1 - 2), 110, BLACK, 1.6))
    b.append(arrow_poly([(ax1, 110), (ax1 - 9, 104), (ax1 - 9, 116)], BLACK))
    b.append(text(tx, 115, "Update", lsize))
    out["model/figures/nesting_timestepping.svg"] = svg(582, 166, "\n".join(b))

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
        w = max(2, x1 - x0 - 1)
        b.append(rect(x0 + 1, top, w, bot - top, "#4d4d4d"))
        b.append(rect(x0 + 2, top + 1, max(1, w - 2), max(1, bot - top - 2), "#999999"))
    for x0, x1, top in right_bars:
        w = max(2, x1 - x0 - 1)
        b.append(rect(x0 + 1, top, w, 212 - top, "#4d4d4d"))
        b.append(rect(x0 + 2, top + 1, max(1, w - 2), max(1, 212 - top - 2), "#e89294"))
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
    # smooth floc silhouettes traced from the original PNG
    for blob_path in [
        "M 112 110 C 113.7 110.2 118.0 110.8 119 112 C 120.0 113.2 119.0 115.0 118 117 C 117.0 119.0 113.8 122.0 113 124 C 112.2 126.0 112.2 127.8 113 129 C 113.8 130.2 117.0 130.2 118 131 C 119.0 131.8 121.2 133.0 119 134 C 116.8 135.0 107.7 137.3 105 137 C 102.3 136.7 102.8 133.5 103 132 C 103.2 130.5 105.3 130.0 106 128 C 106.7 126.0 106.2 121.8 107 120 C 107.8 118.2 110.7 118.5 111 117 C 111.3 115.5 108.8 112.2 109 111 C 109.2 109.8 110.3 109.8 112 110 Z",
        "M 299 112 C 300.5 111.2 302.0 112.2 303 113 C 304.0 113.8 303.2 116.7 305 117 C 306.8 117.3 310.0 115.2 314 115 C 318.0 114.8 326.5 113.5 329 116 C 331.5 118.5 328.2 127.0 329 130 C 329.8 133.0 333.2 133.0 334 134 C 334.8 135.0 335.0 135.0 334 136 C 333.0 137.0 330.3 139.0 328 140 C 325.7 141.0 322.0 140.5 320 142 C 318.0 143.5 317.8 148.0 316 149 C 314.2 150.0 311.5 149.3 309 148 C 306.5 146.7 303.5 141.8 301 141 C 298.5 140.2 295.8 144.0 294 143 C 292.2 142.0 290.3 136.7 290 135 C 289.7 133.3 291.3 135.8 292 133 C 292.7 130.2 292.8 121.5 294 118 C 295.2 114.5 297.5 112.8 299 112 Z",
        "M 445 35 C 447.8 34.2 457.7 36.0 461 37 C 464.3 38.0 463.3 40.7 465 41 C 466.7 41.3 469.7 39.0 471 39 C 472.3 39.0 472.5 39.5 473 41 C 473.5 42.5 472.8 47.0 474 48 C 475.2 49.0 478.0 46.8 480 47 C 482.0 47.2 485.0 46.3 486 49 C 487.0 51.7 485.7 60.7 486 63 C 486.3 65.3 487.2 62.2 488 63 C 488.8 63.8 491.0 66.7 491 68 C 491.0 69.3 490.5 69.8 488 71 C 485.5 72.2 478.5 73.3 476 75 C 473.5 76.7 474.5 80.0 473 81 C 471.5 82.0 469.7 82.3 467 81 C 464.3 79.7 459.2 73.8 457 73 C 454.8 72.2 455.2 75.7 454 76 C 452.8 76.3 451.2 75.8 450 75 C 448.8 74.2 447.0 74.7 447 71 C 447.0 67.3 450.0 56.0 450 53 C 450.0 50.0 447.7 53.3 447 53 C 446.3 52.7 446.2 52.5 446 51 C 445.8 49.5 446.3 45.5 446 44 C 445.7 42.5 444.2 43.5 444 42 C 443.8 40.5 442.2 35.8 445 35 Z",
    ]:
        b.append(f'<path fill="{BLACK}" d="{blob_path}"/>')
    # curved arrows
    a1 = sample_cubic((122, 108), (170, 50), (300, 35), (420, 42), 30)
    b.append(curve_with_arrow(a1, BLACK, 1.8, 10, 4.2))
    a2 = sample_cubic((312, 100), (350, 70), (380, 55), (425, 48), 24)
    b.append(curve_with_arrow(a2, BLACK, 1.8, 10, 4.2))
    a3 = sample_cubic((485, 72), (540, 85), (560, 105), (560, 135), 24)
    b.append(curve_with_arrow(a3, BLACK, 1.8, 10, 4.2))
    a4 = sample_cubic((555, 140), (540, 150), (520, 160), (512, 178), 18)
    b.append(curve_with_arrow(a4, BLACK, 1.8, 10, 4.2))
    a5 = sample_cubic((565, 140), (590, 150), (610, 160), (620, 178), 18)
    b.append(curve_with_arrow(a5, BLACK, 1.8, 10, 4.2))
    # labels
    b.append(text(465, 18, "m(i)+m(j)", 20, "middle"))
    # left formula
    lsize = 12
    lnum = "m(i)+m(j)-m(k)"
    lden = "m(k+1)-m(k)"
    lw = _measure("(m(i)+m(j))*", lsize)
    lfw = max(_measure(lnum, lsize), _measure(lden, lsize)) + 4
    lx = 315
    b.append(text(lx, 168, "(m(i)+m(j))*", lsize, "start"))
    lb0 = lx + lw + 4
    lb1 = lb0 + lfw
    b.append(line(lb0, 163, lb1, 163, BLACK, 1.3))
    b.append(text((lb0 + lb1) / 2, 157, lnum, lsize, "middle"))
    b.append(text((lb0 + lb1) / 2, 179, lden, lsize, "middle"))
    # right formula (kept inside the 793-px canvas)
    rsize = 9
    rnum = "m(k+1)-m(i)+m(j)"
    rden = "m(k+1)-m(k)"
    rw = _measure("(m(i)+m(j))*", rsize)
    rfw = max(_measure(rnum, rsize), _measure(rden, rsize)) + 4
    rx = 793 - 8 - (rw + 4 + rfw)
    b.append(text(rx, 168, "(m(i)+m(j))*", rsize, "start"))
    rb0 = rx + rw + 4
    rb1 = rb0 + rfw
    b.append(line(rb0, 163, rb1, 163, BLACK, 1.1))
    b.append(text((rb0 + rb1) / 2, 157, rnum, rsize, "middle"))
    b.append(text((rb0 + rb1) / 2, 179, rden, rsize, "middle"))
    for cx, name, d, v, m in [
        (110, "class i", "D(i)", "V(i)", "m(i)"),
        (310, "class j", "D(j)", "V(j)", "m(j)"),
        (508, "class k", "D(k)", "V(k)", "m(k)"),
        (628, "class k+1", "D(k+1)", "V(k+1)", "m(k+1)"),
    ]:
        b.append(text(cx, 226, name, 20, "middle"))
        b.append(text(cx, 248, d, 20, "middle"))
        b.append(text(cx, 270, v, 20, "middle"))
        b.append(text(cx, 292, m, 20, "middle"))
    out["model/figures/mustang/flocmod/Figure_01.svg"] = svg(793, 304, "\n".join(b))


    # --- MUSTANG flocmod Figure_02: fractal approach ---------------------
    b = []
    b.append(text(107, 24, "Real floc", 20, "middle"))
    b.append(text(370, 16, "Real floc diameter", 20, "middle"))
    b.append(text(370, 42, "(Fractal approach)", 20, "middle"))
    # Dp double arrow
    b.append(math_text(160, 88, [("i", "D"), ("subi", "p")], 16))
    b.append(line(144, 102, 178, 102, BLACK, 2))
    b.append(arrow_poly([(140, 102), (150, 97), (150, 107)], BLACK))
    b.append(arrow_poly([(182, 102), (172, 97), (172, 107)], BLACK))
    # D double arrow
    b.append(math_text(352, 82, [("i", "D")], 16))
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
    # right: light gray primary circles fully inside the big floc
    for dx, dy in [
        (-17, -66), (-52, -42), (13, -57), (-30, -25), (32, -28), (-72, 28),
        (2, -12), (-28, 12), (18, 15), (52, 8), (-45, 36), (-5, 36),
        (34, 38), (66, -12), (-20, 74), (20, 74), (72, 38), (-76, 5),
    ]:
        cx, cy = 357 + dx, 220 + dy
        b.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="white"/>')
        b.append(ellipse_ring(cx, cy, r, r, "#c8c8c8", 2))
    # big floc outline
    b.append(ellipse_ring(357, 220, 90, 90, BLACK, 2.5))
    # bottom-left legend
    b.append(rich_text(20, 362, [("N number of primary particles D", "n"), ("p", "sub")], 15))
    b.append(text(20, 378, "Mass M", 15, "start"))
    b.append(text(20, 394, "Volume V", 15, "start"))
    b.append(text(20, 410, "Diameter D", 15, "start"))
    b.append(text(20, 426, "Fractal dimension nf", 15, "start"))
    # bottom-right formulas (LaTeX-like layout)
    b.append(math_text(295, 362, [
        ("i", "N"), ("n", "="), ("n", "("), ("i", "D"), ("n", "/"), ("i", "D"),
        ("subi", "p"), ("n", ")"), ("supi", "nf"),
    ], 15))
    b.append(math_text(295, 390, [
        ("i", "M"), ("n", "="), ("i", "\u03c1"), ("subi", "s"), ("sp", "0.22"),
        ("i", "\u03c0"), ("n", "/"), ("n", "6"), ("sp", "0.28"),
        ("i", "D"), ("subsup", "p", "3", True, False), ("sp", "0.22"),
        ("n", "("), ("i", "D"), ("n", "/"), ("i", "D"), ("subi", "p"),
        ("n", ")"), ("supi", "nf"),
    ], 15))
    b.append(math_text(295, 418, [
        ("i", "\u03c1"), ("n", "-"), ("i", "\u03c1"), ("subi", "w"), ("n", "="),
        ("n", "("), ("i", "\u03c1"), ("subi", "s"), ("n", "-"), ("i", "\u03c1"),
        ("subi", "w"), ("n", ")"), ("sp", "0.22"), ("n", "("), ("i", "D"),
        ("subi", "p"), ("n", "/"), ("i", "D"), ("n", ")"),
        ("supn", "3-"), ("supi", "nf"),
    ], 15))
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
