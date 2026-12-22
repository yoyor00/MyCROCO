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
FONT = "DejaVu Sans, Helvetica, Arial, sans-serif"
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
        b.append(text(cx - 18, 232, "q", 38, "start", style="italic"))
        b.append(text(cx + 6, 244, lab, 24, "start"))
    mid = xs[3]
    b.append(f'<ellipse cx="{mid:.1f}" cy="155" rx="12" ry="95" fill="{ORANGE}"/>')
    b.append(text(mid - 4, 30, "q\u0303", 38, "end", ORANGE, style="italic"))
    b.append(text(mid + 2, 42, "i-1/2", 24, "start", ORANGE))
    b.append(text(mid - 14, 172, "u", 34, "end", BLACK, style="italic"))
    b.append(text(mid - 8, 184, "i-1/2", 22, "start"))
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
    b = [rect(10, 15, 165, 365, "#d9d9d9"), rect(425, 15, 165, 365, "#d9d9d9"),
         line(45, 115, 555, 115, "#404040", 2), line(45, 315, 555, 315, "#404040", 2)]
    b.append(text(115, 60, "land", 22, "middle"))
    b.append(text(305, 60, "water", 22, "middle"))
    b.append(text(505, 60, "land", 22, "middle"))
    b.append(text(290, 108, "v", 26, "start", style="italic"))
    b.append(text(310, 116, "i,j+1", 17, "start"))
    b.append(text(290, 308, "v", 26, "start", style="italic"))
    b.append(text(310, 316, "i,j", 17, "start"))
    b.append(text(294, 236, "\u03c1", 30, "start", style="italic"))
    b.append(text(316, 244, "i,j", 17, "start"))
    # arrows
    b.append(arrow_poly([(145, 202), (235, 202), (235, 194), (260, 210), (235, 226), (235, 218), (145, 218)], "#5b9bd5"))
    b.append(arrow_poly([(455, 202), (365, 202), (365, 194), (340, 210), (365, 226), (365, 218), (455, 218)], "#5b9bd5"))
    b.append(text(125, 205, "(a)", 20, "middle", "#1f4e79"))
    b.append(text(475, 205, "(b)", 20, "middle", "#1f4e79"))
    b.append(text(202, 258, "u", 26, "start", style="italic"))
    b.append(text(222, 266, "i,j", 17, "start"))
    b.append(text(365, 258, "u", 26, "start", style="italic"))
    b.append(text(385, 266, "i+1,j", 17, "start"))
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
    b.append(line(15, axis_y, 1230, axis_y, BLACK, 3))
    b.append(arrow_poly([(1222, axis_y - 8), (1244, axis_y), (1222, axis_y + 8)], BLACK))
    nodes = [200, 410, 615, 815, 1025]
    ys = [92, 260, 385, 185, 258]
    # intermediate half-step ticks
    for x in (85, 300, 520, 715, 915, 1120, 1180):
        b.append(line(x, axis_y - 10, x, axis_y + 10, BLACK, 2))
    for x, y, lab in zip(nodes, ys, ["i-3", "i-2", "i-1", "i", "i+1"]):
        # dashed vertical line
        yy = y + 14
        while yy < axis_y - 12:
            b.append(line(x, yy, x, min(yy + 7, axis_y - 12), BLACK, 1.5))
            yy += 12
        b.append(circle_ring(x, y, 11, "#404040", 2))
        # node tick/cross on axis
        b.append(line(x, axis_y - 12, x, axis_y + 12, BLACK, 2))
        b.append(line(x - 6, axis_y - 6, x + 6, axis_y + 6, BLACK, 2))
        b.append(line(x - 6, axis_y + 6, x + 6, axis_y - 6, BLACK, 2))
        # q labels above points
        qx = {200: 145, 410: 355, 615: 560, 815: 770, 1025: 975}[x]
        qy = {200: 55, 410: 225, 615: 350, 815: 145, 1025: 220}[x]
        b.append(text(qx, qy, "q", 36, "start", style="italic"))
        b.append(text(qx + 22, qy + 12, lab, 24, "start"))
        # x labels below axis
        b.append(text(x - 55, 630, "x", 34, "start", style="italic"))
        b.append(text(x - 33, 643, lab, 23, "start"))
    c1 = sample_cubic((200, 92), (290, 150), (340, 245), (410, 260), 20) + sample_cubic((410, 260), (480, 275), (540, 340), (615, 385), 20)
    c2 = sample_cubic((410, 260), (500, 315), (545, 370), (615, 385), 20) + sample_cubic((615, 385), (680, 390), (750, 310), (815, 185), 20)
    c3 = sample_cubic((615, 385), (680, 350), (745, 150), (815, 185), 20) + sample_cubic((815, 185), (900, 225), (960, 258), (1025, 258), 20)
    b.append(curve_ribbon(c1, "#5b2c8d", 5))
    b.append(curve_ribbon(c2, "#c00000", 5))
    b.append(curve_ribbon(c3, "#7f7f7f", 5))
    xm = 715
    yy = 150
    while yy < axis_y:
        b.append(line(xm, yy, xm, min(yy + 8, axis_y), "#0000ff", 2))
        yy += 14
    for y in (230, 265, 300):
        b.append(f'<circle cx="{xm}" cy="{y}" r="6" fill="#7f7f7f"/>')
    b.append(v_arrow(xm, 120, 175, "#0000ff", 3, 10))
    b.append(v_arrow(xm, 640, 600, "#0000ff", 3, 10))
    b.append(text(xm - 8, 82, "q\u0303", 36, "start", "#0000ff", style="italic"))
    b.append(text(xm + 16, 94, "k-1/2", 24, "start", "#0000ff"))
    b.append(text(xm - 8, 696, "x", 34, "start", "#0000ff", style="italic"))
    b.append(text(xm + 14, 709, "i-1/2", 23, "start", "#0000ff"))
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
        ((0, 21), (40, 90), (80, 145), (104, 150)),
        ((0, 21), (80, 80), (170, 140), (247, 151)),
        ((0, 21), (120, 70), (280, 120), (384, 151)),
        ((392, 21), (300, 70), (160, 120), (118, 150)),
        ((392, 21), (330, 90), (280, 140), (261, 151)),
    ]
    for p0, p1, p2, p3 in curves:
        b.append(curve_with_arrow(sample_cubic(p0, p1, p2, p3, 24), BLACK, 1.5, 5))
    # dashed update arrow from bottom-right circle to top-right circle
    dashed = sample_cubic((400, 151), (425, 120), (425, 65), (400, 29), 20)
    for i in range(0, len(dashed) - 1, 2):
        b.append(line(dashed[i][0], dashed[i][1], dashed[i + 1][0], dashed[i + 1][1], BLACK, 1.5))
    b.append(arrow_poly([(400, 29), (394, 38), (406, 36)], BLACK))
    b.append(text(190, 14, "\u0394t0", 14, "middle", style="italic"))
    for x in (60, 200, 335):
        b.append(text(x, 150, "\u0394t1", 14, "middle", style="italic"))
    # legend
    b.append(h_arrow(450, 498, 48, BLACK, 1.5, 6))
    b.append(text(506, 53, "Interpolation", 12))
    for x in range(450, 496, 10):
        b.append(line(x, 110, x + 6, 110, BLACK, 1.5))
    b.append(arrow_poly([(498, 110), (490, 105), (490, 115)], BLACK))
    b.append(text(506, 115, "Update", 12))
    out["model/figures/nesting_timestepping.svg"] = svg(582, 166, "\n".join(b))

    # --- cpl_scheme_pour_doc: full OW coupling timeline -----------------
    b = []
    b.append(text(360, 25, "OW COUPLING \u2013 EXAMPLE \u2013 LOCTRANS operation on fields before exchange",
                  16, "middle", weight="bold"))
    b.append(line(45, 45, 675, 45, BLACK, 2))
    # parameter blocks (subscripts as separate small text)
    b.append(text(60, 88, "dt", 12))
    b.append(text(73, 92, "wave", 8))
    b.append(text(110, 88, "= 90s", 12))
    b.append(text(60, 108, "dt", 12))
    b.append(text(73, 112, "oce", 8))
    b.append(text(110, 108, "= 180 s", 12))
    b.append(text(60, 128, "dt", 12))
    b.append(text(73, 132, "coupling", 8))
    b.append(text(110, 128, "= 360s for both models", 12))
    b.append(text(310, 88, "WAVE => OCE lag = dt", 12))
    b.append(text(440, 92, "wave", 8))
    b.append(text(465, 88, "= 90s", 12))
    b.append(text(310, 108, "OCE => WAVE lag = dt", 12))
    b.append(text(440, 112, "oce", 8))
    b.append(text(465, 108, "= 180s", 12))
    b.append(text(310, 128, "Fields exchanged with a ", 12))
    b.append(text(455, 128, "LOCTRANS operation", 12, weight="bold"))
    # bands
    b.append(rect(25, 163, 670, 55, "#fde4cc"))
    b.append(rect(25, 401, 670, 55, "#cfdfef"))
    b.append(text(35, 188, "WAVE", 11, weight="bold"))
    b.append(text(35, 207, "wave_ini", 10))
    b.append(text(32, 300, "OASIS", 11, weight="bold"))
    b.append(text(35, 420, "oce_ini", 10))
    b.append(text(35, 436, "OCE", 11, weight="bold"))
    # timelines
    wave_y, oce_y = 207, 417
    wave_ticks = [75, 112, 151, 190, 236, 277, 317, 357, 404, 474, 514, 553, 593, 641]
    wave_labels = ["0", "90", "180", "270", "360", "450", "540", "630", "720",
                   "3240", "3330", "3420", "3510", "3600"]
    # wave timeline: left segment, dots, right segment
    b.append(line(79, wave_y, 404, wave_y, BLACK, 2))
    b.append(line(470, wave_y, 641, wave_y, BLACK, 2))
    for x in (414, 423, 432, 441, 450, 459):
        b.append(f'<circle cx="{x}" cy="{wave_y}" r="1.3" fill="{BLACK}"/>')
    for x in wave_ticks:
        b.append(line(x, wave_y - 8, x, wave_y + 8, BLACK, 2))
    for x, lab in zip(wave_ticks, wave_labels):
        b.append(text(x, 196, lab, 9, "middle"))
    # advance-step arrowheads on wave timeline between ticks
    for a, c in zip(wave_ticks[:-1], wave_ticks[1:]):
        if c - a > 20:
            mid = (a + c) / 2
            b.append(arrow_poly([(mid + 8, wave_y), (mid - 4, wave_y - 4), (mid - 4, wave_y + 4)], BLACK))
    # gray downward arrows from wave timeline
    for x in (112, 151, 190, 277, 317, 357, 514, 553, 593):
        b.append(v_arrow(x, wave_y + 4, 236, LGRAY, 3, 8))
    # OASIS orange / blue lines
    for x in (414, 423, 432, 441, 450, 459):
        b.append(f'<circle cx="{x}" cy="240" r="1.2" fill="{ORANGE}"/>')
        b.append(f'<circle cx="{x}" cy="390" r="1.2" fill="{DBLUE}"/>')
    b.append(line(74, 240, 404, 240, ORANGE, 3))
    b.append(line(470, 240, 643, 240, ORANGE, 3))
    b.append(line(78, 390, 404, 390, DBLUE, 3))
    b.append(line(470, 390, 643, 390, DBLUE, 3))
    # small coupling squares on OASIS lines
    for x in (75, 238, 408, 475, 644):
        b.append(rect(x - 5, 234, 10, 12, ORANGE))
        b.append(rect(x - 5, 384, 10, 12, DBLUE))
    b.append(text(40, 252, "oasis_wave.nc", 9, fill=ORANGE))
    b.append(text(718, 252, "oasis_wave.nc", 9, "end", ORANGE))
    b.append(text(40, 402, "oasis_oce.nc", 9, fill=DBLUE))
    b.append(text(718, 402, "oasis_oce.nc", 9, "end", DBLUE))
    # coupling vertical arrows (blue up, orange down)
    for x in (75, 238, 408, 475, 644):
        b.append(v_arrow(x + 3, oce_y, wave_y, DBLUE, 2.5, 8))
        b.append(v_arrow(x - 3, wave_y, oce_y, ORANGE, 2.5, 8))
    # OASIS operation labels
    for x in (135, 305, 500):
        b.append(text(x, 270, "LOCTRANS operation =>", 8, fill=ORANGE))
        b.append(text(x, 352, "LOCTRANS operation =>", 8, fill=DBLUE))
    # middle time labels
    for x, lab in [(90, "0"), (238, "360"), (408, "720"), (475, "3240"), (644, "3600")]:
        b.append(text(x, 302, lab, 10, "middle", weight="bold"))
    # OCE timeline
    oce_ticks = [77, 155, 235, 325, 404, 471, 561, 641]
    oce_labels = ["0", "180", "360", "540", "720", "3240", "3420", "3600"]
    b.append(line(77, oce_y, 404, oce_y, BLACK, 2))
    b.append(line(470, oce_y, 641, oce_y, BLACK, 2))
    for x in (414, 423, 432, 441, 450, 459):
        b.append(f'<circle cx="{x}" cy="{oce_y}" r="1.3" fill="{BLACK}"/>')
    for x in oce_ticks:
        b.append(line(x, oce_y - 8, x, oce_y + 8, BLACK, 2))
    for x, lab in zip(oce_ticks, oce_labels):
        b.append(text(90 if x == 77 else x, 432, lab, 9, "middle"))
    for a, c in zip(oce_ticks[:-1], oce_ticks[1:]):
        if c - a > 20:
            mid = (a + c) / 2
            b.append(arrow_poly([(mid + 8, oce_y), (mid - 4, oce_y - 4), (mid - 4, oce_y + 4)], BLACK))
    # gray upward arrows from OCE timeline
    for x in (155, 325, 561):
        b.append(v_arrow(x, oce_y - 4, 394, LGRAY, 3, 8))
    # numbered circles
    for num, (x, y) in [("1", (58, 405)), ("2", (90, 447)), ("3", (195, 405)),
                        ("4", (232, 405)), ("5", (285, 447)), ("6", (360, 405))]:
        b.append(circle_ring(x, y, 8, BLACK, 1.5))
        b.append(text(x, y + 3, num, 9, "middle"))
    # legend
    rows = [("advance model time step", BLACK), ("send model field to the coupler", LGRAY),
            ("receive ocean field from the coupler", DBLUE), ("receive wave field from the coupler", ORANGE)]
    for i, (lab, col) in enumerate(rows):
        y = 479 + i * 17
        b.append(h_arrow(40, 86, y - 3, col, 2, 6))
        b.append(text(92, y, lab, 10))
    b.append(line(340, 476, 390, 476, BLACK, 2))
    b.append(text(398, 479, "model time line", 10))
    b.append(line(340, 507, 390, 507, DBLUE, 2))
    b.append(line(340, 516, 390, 516, ORANGE, 2))
    b.append(text(398, 513, "OASIS time lines for ocean and wave fields", 10))
    out["model/figures/cpl_scheme_pour_doc.svg"] = svg(720, 540, "\n".join(b))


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
