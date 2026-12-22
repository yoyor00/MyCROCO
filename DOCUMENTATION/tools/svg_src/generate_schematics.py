#!/usr/bin/env python3
"""Reproducible generator for hand-authored schematic SVGs.

Writes SVGs beside the original bitmaps under DOCUMENTATION/source/.
Style: transparent background, generic sans-serif font stack, explicit viewBox,
no embedded rasters/external URLs/scripts. Shapes use solid fills only (no SVG
strokes/patterns) because ImageMagick's built-in SVG renderer (used by
check_svg.py --render) does not render stroke attributes reliably.
Verified with check_svg.py --render. (TikZ-generated figures live in
DOCUMENTATION/tikz_figures/ instead.)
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
    # orange hatching strips: the left group (Reduc_u = 0.5) has thinner
    # strips, the right group (Reduc_u = 0.25) extends closer to the centre
    # (x0, x1, top y, top h, bottom y, bottom h)
    for xa, xb, yt, ht, yb, hb in [
        (443, 687, 180, 49, 369, 53),
        (704, 938, 180, 49, 369, 53),
        (955, 1199, 180, 49, 369, 53),
        (1216, 1444, 180, 79, 343, 79),
        (1461, 1690, 180, 79, 343, 79),
    ]:
        b.append(hatch_rect(xa, yt, xb - xa, ht, "#e88c45", spacing=16, thickness=7))
        b.append(hatch_rect(xa, yb, xb - xa, hb, "#e88c45", spacing=16, thickness=7))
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
