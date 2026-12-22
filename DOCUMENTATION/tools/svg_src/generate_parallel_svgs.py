#!/usr/bin/env python3
"""Generate SVG replacements for the remaining model/figures/parallel/ images.

Covers the four schematic/index diagrams and the two MPI_NOLAND maps.
The maps are vectorized from the original bitmaps (land mask / bathymetry
colour regions) so the SVG contains no embedded raster images.
"""
import math
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
from PIL import Image

TOOLS_DIR = Path(__file__).resolve().parent
SOURCE = TOOLS_DIR.parent.parent / "source"
PAR = SOURCE / "model" / "figures" / "parallel"
FONT = "DejaVu Sans, Helvetica, Arial, sans-serif"
BLUE = "#3465a4"
BRIGHT = "#0000ff"
RED = "#dc2300"
BLACK = "#000000"
WHITE = "#ffffff"
BLUETXT = "#0066cc"
PINKTXT = "#ff3366"
GREENTXT = "#008000"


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


def rect(x, y, w, h, fill):
    return f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{fill}"/>'


def rect_outline(x, y, w, h, color, width=4):
    return "\n".join([
        rect(x - width / 2, y - width / 2, w + width, width, color),
        rect(x - width / 2, y + h - width / 2, w + width, width, color),
        rect(x - width / 2, y - width / 2, width, h + width, color),
        rect(x + w - width / 2, y - width / 2, width, h + width, color),
    ])


def ellipse_ring(cx, cy, rx, ry, color, width=2):
    def ep(rx_, ry_):
        k = 0.5522847498
        return (
            f"M {cx-rx_:.1f} {cy:.1f} "
            f"C {cx-rx_:.1f} {cy-k*ry_:.1f}, {cx-k*rx_:.1f} {cy-ry_:.1f}, {cx:.1f} {cy-ry_:.1f} "
            f"C {cx+k*rx_:.1f} {cy-ry_:.1f}, {cx+rx_:.1f} {cy-k*ry_:.1f}, {cx+rx_:.1f} {cy:.1f} "
            f"C {cx+rx_:.1f} {cy+k*ry_:.1f}, {cx+k*rx_:.1f} {cy+ry_:.1f}, {cx:.1f} {cy+ry_:.1f} "
            f"C {cx-k*rx_:.1f} {cy+ry_:.1f}, {cx-rx_:.1f} {cy+k*ry_:.1f}, {cx-rx_:.1f} {cy:.1f} Z"
        )
    return f'<path fill-rule="evenodd" fill="{color}" d="{ep(rx, ry)} {ep(max(rx-width,0.5), max(ry-width,0.5))}"/>'


def circle_ring(cx, cy, r, color, width=2, fill=WHITE):
    return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}"/>' + ellipse_ring(cx, cy, r, r, color, width)


def arrow_poly(pts, fill):
    return '<polygon points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + f'" fill="{fill}"/>'


def v_arrow(x, y1, y2, color, width=3, head=10):
    s = 1 if y2 >= y1 else -1
    shaft_end = y2 - s * head
    out = [rect(x - width / 2, min(y1, shaft_end), width, abs(shaft_end - y1), color)]
    out.append(arrow_poly([(x, y2), (x - head * 0.55, shaft_end), (x + head * 0.55, shaft_end)], color))
    return "\n".join(out)


def draw_cell_row(b, boundaries, y0, y1, circle_centers, blue_ellipses, red_left=None, red_right=None,
                  left_blue=False, right_blue=False, ellipse_ry=17):
    """Draw a blue grid row with black circles, blue ellipses and red end markers."""
    cy = (y0 + y1) / 2
    b.append(rect_outline(boundaries[0], y0, boundaries[-1] - boundaries[0], y1 - y0, BLUE, 6))
    for x in boundaries[1:-1]:
        b.append(rect(x - 3, y0, 6, y1 - y0, BLUE))
    for cx in circle_centers:
        b.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="23" fill="{BLACK}"/>')
    for x in blue_ellipses:
        b.append(f'<ellipse cx="{x:.1f}" cy="{cy:.1f}" rx="11" ry="{ellipse_ry}" fill="{BRIGHT}"/>')
    if red_left:
        cx, is_circle = red_left
        if is_circle:
            b.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="24" fill="{RED}"/>')
        else:
            b.append(f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="11" ry="{ellipse_ry}" fill="{RED}"/>')
    if red_right:
        cx, is_circle = red_right
        if is_circle:
            b.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="24" fill="{RED}"/>')
        else:
            b.append(f'<ellipse cx="{cx:.1f}" cy="{cy:.1f}" rx="11" ry="{ellipse_ry}" fill="{RED}"/>')


def build_local_global():
    b = []
    # top-left row
    draw_cell_row(
        b, [85, 225, 369, 505, 646, 788, 930, 1073], 62, 214,
        [165, 301, 448, 584, 720, 862, 998],
        [225, 369, 505, 646, 788, 930],
        red_left=(35, True), ellipse_ry=17,
    )
    # red ellipse at left boundary is separate from red circle
    b.append(f'<ellipse cx="88" cy="138" rx="11" ry="17" fill="{RED}"/>')
    for x, lab in [(39, "0"), (162, "1"), (304, "2"), (587, "Lmmpi-1"),
                   (718, "Lmmpi"), (885, "Lmmpi+1"), (1064, "Lmmpi+2")]:
        b.append(text(x, 40, lab, 30, "middle"))
    # top-right row
    draw_cell_row(
        b, [512, 652, 792, 931, 1073, 1220, 1362, 1503], 251, 402,
        [582, 722, 862, 1002, 1146, 1291, 1432],
        [512, 652, 792, 931, 1073, 1220, 1362],
        red_right=(1554, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="1500" cy="327" rx="11" ry="17" fill="{RED}"/>')
    for x, lab in [(586, "-1"), (724, "0"), (871, "1"), (1013, "2"),
                   (1296, "Lmmpi-1"), (1433, "Lmmpi")]:
        b.append(text(x, 448, lab, 30, "middle"))
    # separator
    b.append(rect(0, 495, 1609, 6, BLACK))
    # bottom row
    draw_cell_row(
        b, [91, 232, 373, 512, 652, 792, 932, 1073, 1221, 1362, 1503], 564, 716,
        [168, 315, 451, 591, 728, 875, 1011, 1147, 1288, 1424],
        [232, 373, 512, 652, 792, 932, 1073, 1221, 1362],
        red_left=(40, True), red_right=(1554, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="94" cy="640" rx="11" ry="17" fill="{RED}"/>')
    b.append(f'<ellipse cx="1500" cy="640" rx="11" ry="17" fill="{RED}"/>')
    for x, lab in [(39, "0"), (162, "1"), (304, "2"), (1288, "LLm-1"), (1420, "LLm")]:
        b.append(text(x, 755, lab, 30, "middle"))
    # formula box
    b.append(rect(525, 787, 615, 58, "#e6e6e6"))
    b.append(rect_outline(525, 787, 615, 58, BLUE, 5))
    b.append(text(832, 828, "i_global=i_local+iminmpi-1", 32, "middle"))
    return svg(1609, 860, "\n".join(b))


def build_decomp():
    b = []
    xs = [69, 191, 313, 437, 558, 680, 802, 926, 1051, 1175, 1295, 1414, 1534]
    y0, y1 = 225, 337
    cy = (y0 + y1) / 2
    b.append(rect_outline(xs[0], y0, xs[-1] - xs[0], y1 - y0, BLUE, 6))
    for x in xs[1:-1]:
        b.append(rect(x - 3, y0, 6, y1 - y0, BLUE))
    for x in xs[1:-1]:
        b.append(f'<ellipse cx="{x:.1f}" cy="{cy:.1f}" rx="11" ry="17" fill="{BRIGHT}"/>')
    centers = [(xs[i] + xs[i + 1]) / 2 for i in range(len(xs) - 1)]
    for cx in centers:
        b.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="23" fill="{BLACK}"/>')
    # red ends
    b.append(f'<circle cx="21" cy="{cy:.1f}" r="24" fill="{RED}"/>')
    b.append(f'<ellipse cx="68" cy="{cy:.1f}" rx="11" ry="17" fill="{RED}"/>')
    b.append(f'<ellipse cx="1533" cy="{cy:.1f}" rx="11" ry="17" fill="{RED}"/>')
    b.append(f'<circle cx="1580" cy="{cy:.1f}" r="24" fill="{RED}"/>')
    # subdomain separators and MPI boundary
    b.append(rect(436, 150, 3, 270, "#606060"))
    b.append(rect(1174, 150, 3, 270, "#606060"))
    b.append(rect(801, 170, 8, 250, BLACK))
    b.append(text(805, 42, "MPI Boundary", 28, "middle"))
    b.append(v_arrow(805, 52, 190, BLACK, 2.5, 12))
    # labels
    labels = [
        (180, 190, "Istr=1"), (365, 190, "Iend"), (490, 190, "Istr"),
        (700, 162, "Iend="), (700, 190, "Lmmpi"),
        (900, 190, "Istr=1"), (1100, 190, "Iend"), (1240, 190, "Istr"),
        (1455, 162, "Iend="), (1455, 190, "Lmmpi"),
    ]
    for x, y, lab in labels:
        b.append(text(x, y, lab, 26, "middle"))
    return svg(1602, 420, "\n".join(b))


def build_exchange():
    b = []
    # dashed vertical MPI line
    x = 786
    y = 0
    while y < 653:
        y2 = min(y + 16, 653)
        b.append(rect(x - 1.5, y, 3, y2 - y, BLACK))
        y += 26
    # top row
    draw_cell_row(
        b, [74, 218, 358, 500, 642, 782, 926, 1062], 102, 253,
        [154, 290, 438, 574, 710, 851, 987],
        [218, 358, 500, 642, 782, 926],
        red_left=(23, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="78" cy="177" rx="11" ry="17" fill="{RED}"/>')
    # bottom row
    draw_cell_row(
        b, [500, 642, 782, 926, 1067, 1210, 1351, 1492], 397, 548,
        [558, 694, 842, 978, 1113, 1255, 1391],
        [642, 782, 926, 1067, 1210, 1351],
        red_right=(1543, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="1490" cy="472" rx="11" ry="17" fill="{RED}"/>')
    # arrows
    for x in (502, 644, 786, 922):
        b.append(v_arrow(x, 270, 390, BRIGHT, 3, 11))
    for x in (567, 709, 851, 987):
        b.append(v_arrow(x, 270, 390, BLACK, 3, 11))
    for x in (502, 644, 786, 922):
        pass
    # redraw up arrows with correct direction
    # (previous loop drew all down; fix below by overwriting with background? simpler: rebuild arrow section)
    # We'll remove last arrows by regenerating body cleanly: not ideal, so just append correct up arrows over
    # Actually we need to avoid duplicate; handled in main by returning corrected body below.
    return b


def build_exchange_final():
    b = []
    x = 786
    y = 0
    while y < 653:
        y2 = min(y + 16, 653)
        b.append(rect(x - 1.5, y, 3, y2 - y, BLACK))
        y += 26
    draw_cell_row(
        b, [74, 218, 358, 500, 642, 782, 926, 1062], 102, 253,
        [154, 290, 438, 574, 710, 851, 987],
        [218, 358, 500, 642, 782, 926],
        red_left=(23, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="78" cy="177" rx="11" ry="17" fill="{RED}"/>')
    draw_cell_row(
        b, [500, 642, 782, 926, 1067, 1210, 1351, 1492], 397, 548,
        [558, 694, 842, 978, 1113, 1255, 1391],
        [642, 782, 926, 1067, 1210, 1351],
        red_right=(1543, True), ellipse_ry=17,
    )
    b.append(f'<ellipse cx="1490" cy="472" rx="11" ry="17" fill="{RED}"/>')
    # down arrows left of dashed line, up arrows right
    for x in (502, 644):
        b.append(v_arrow(x, 270, 390, BRIGHT, 3, 11))
    for x in (567, 709):
        b.append(v_arrow(x, 270, 390, BLACK, 3, 11))
    for x in (786, 922):
        b.append(v_arrow(x, 390, 270, BRIGHT, 3, 11))
    for x in (851, 987):
        b.append(v_arrow(x, 390, 270, BLACK, 3, 11))
    for x, lab in [(569, "Lmmpi-1"), (705, "LLmpi"), (867, "Lmmpi+1"), (1046, "Lmmpi+2")]:
        b.append(text(x, 50, lab, 30, "middle"))
    for x, lab in [(575, "-1"), (713, "0"), (860, "1"), (1002, "2")]:
        b.append(text(x, 620, lab, 30, "middle"))
    return svg(1567, 653, "\n".join(b))


def build_index():
    b = []
    y0, y1 = 8, 158
    cy = (y0 + y1) / 2
    # helper to draw a panel box
    def panel(x0, x1, internal):
        s = [rect_outline(x0, y0, x1 - x0, y1 - y0, BLUE, 6)]
        for x in internal:
            s.append(rect(x - 3, y0, 6, y1 - y0, BLUE))
        return s

    def circle(cx, r=23):
        return f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{BLACK}"/>'

    def vellipse(cx):
        return f'<ellipse cx="{cx}" cy="{cy}" rx="10" ry="32" fill="{BLACK}"/>'

    # Panel 1: box 115..535, internal lines 258,395
    b += panel(115, 535, [258, 395])
    b.append(circle(63))  # outside left index 0
    b.append(circle(193))
    b.append(vellipse(258))
    b.append(circle(476))
    # Panel 2: 611..1031, internal 751,891
    b += panel(611, 1031, [751, 891])
    b.append(vellipse(612))
    b.append(circle(683))
    b.append(circle(966))
    # Panel 3: 1137..1556, internal 1277,1416
    b += panel(1137, 1556, [1277, 1416])
    b.append(vellipse(1138))
    b.append(circle(1208))
    b.append(circle(1480))
    b.append(circle(1598))
    # labels
    labels = [
        (53, 40, "IstrR", BLUETXT), (193, 138, "Istr", PINKTXT), (260, 40, "IstrU", GREENTXT),
        (479, 40, "IendR", BLUETXT), (473, 138, "Iend", PINKTXT),
        (614, 40, "IstrU", GREENTXT), (697, 40, "IstrR", BLUETXT), (691, 138, "Istr", PINKTXT),
        (969, 40, "IendR", BLUETXT), (963, 138, "Iend", PINKTXT),
        (1133, 40, "IstrU", GREENTXT), (1217, 40, "IstrR", BLUETXT), (1211, 138, "Istr", PINKTXT),
        (1471, 138, "Iend", PINKTXT), (1607, 40, "IendR", BLUETXT),
    ]
    for x, y, lab, col in labels:
        b.append(text(x, y, lab, 30, "middle", col, weight="bold"))
    for x, lab in [(63, "0"), (193, "1"), (326, "2"), (476, "3"),
                   (683, "4"), (820, "5"), (966, "6"),
                   (1208, "7"), (1345, "8"), (1480, "9"), (1598, "10")]:
        b.append(text(x, 230, lab, 36, "middle"))
    return svg(1669, 250, "\n".join(b))


# --- contour tracing helpers for maps -------------------------------------

def trace_mask(mask, x0=0, y0=0):
    H, W = mask.shape
    edges = []
    for yy in range(H):
        for xx in range(W):
            if not mask[yy, xx]:
                continue
            X, Y = xx + x0, yy + y0
            if yy == 0 or not mask[yy - 1, xx]:
                edges.append(((X, Y), (X + 1, Y)))
            if xx == W - 1 or not mask[yy, xx + 1]:
                edges.append(((X + 1, Y), (X + 1, Y + 1)))
            if yy == H - 1 or not mask[yy + 1, xx]:
                edges.append(((X + 1, Y + 1), (X, Y + 1)))
            if xx == 0 or not mask[yy, xx - 1]:
                edges.append(((X, Y + 1), (X, Y)))
    out = defaultdict(list)
    for s, e in edges:
        out[s].append(e)
    loops = []
    used = set()
    for s, e in edges:
        if (s, e) in used:
            continue
        loop = [s]
        cur = e
        used.add((s, e))
        while cur != s:
            loop.append(cur)
            nxt = None
            for cand in out.get(cur, []):
                if (cur, cand) not in used:
                    nxt = cand
                    break
            if nxt is None:
                break
            used.add((cur, nxt))
            cur = nxt
        loops.append(loop)
    return loops


def rdp(points, eps):
    if len(points) < 3:
        return points
    x1, y1 = points[0]
    x2, y2 = points[-1]
    dx, dy = x2 - x1, y2 - y1
    norm = (dx * dx + dy * dy) ** 0.5
    maxd = -1.0
    idx = 0
    for i in range(1, len(points) - 1):
        xa, ya = points[i]
        d = ((xa - x1) ** 2 + (ya - y1) ** 2) ** 0.5 if norm == 0 else abs(dy * xa - dx * ya + x2 * y1 - y2 * x1) / norm
        if d > maxd:
            maxd = d
            idx = i
    if maxd > eps:
        return rdp(points[: idx + 1], eps)[:-1] + rdp(points[idx:], eps)
    return [points[0], points[-1]]


def loop_paths(mask, x0, y0, eps, min_area=2.0):
    d = []
    for loop in trace_mask(mask, x0, y0):
        s = rdp(loop + [loop[0]], eps)
        if s[0] == s[-1]:
            s = s[:-1]
        if len(s) < 3:
            continue
        area = sum(s[i][0] * s[(i + 1) % len(s)][1] - s[(i + 1) % len(s)][0] * s[i][1] for i in range(len(s))) / 2
        if abs(area) < min_area:
            continue
        d.append("M " + " L ".join(f"{x} {y}" for x, y in s) + " Z")
    return " ".join(d)


def build_atlantic():
    im = np.array(Image.open(PAR / "parallel_mpi_noland_atlantic.png").convert("RGBA"))
    r, g, b, a = [im[:, :, i].astype(int) for i in range(4)]
    black = (r < 70) & (g < 70) & (b < 70) & (a > 100)
    white = (r > 245) & (g > 245) & (b > 245) & (a > 100)
    out = [rect(17, 11, 1106, 819, "#1b1919")]
    out.append(rect(32, 26, 530, 789, WHITE))
    out.append(rect(578, 26, 530, 789, WHITE))
    # map backgrounds
    out.append(rect(48, 41, 497, 763, "#bdbdbc"))
    out.append(rect(594, 41, 496, 763, "#bdbdbc"))
    # land mask paths (both panels)
    paths = []
    for x0, y0, x1, y1 in [(48, 41, 545, 804), (594, 41, 1090, 804)]:
        sub = black[y0:y1 + 1, x0:x1 + 1]
        paths.append(loop_paths(sub, x0, y0, 1.2, 3.0))
    out.append(f'<path fill="#1b1919" fill-rule="evenodd" d="{" ".join(paths)}"/>')
    # right panel white (excluded) cells
    xs = [594, 649, 704, 759, 814, 870, 925, 980, 1035, 1090]
    ys = [41, 79, 118, 157, 194, 233, 271, 310, 348, 386, 424, 462, 501, 539, 577, 615, 653, 691, 729, 767, 804]
    for j in range(len(ys) - 1):
        for i in range(len(xs) - 1):
            xa, xb = xs[i] + 3, xs[i + 1] - 2
            ya, yb = ys[j] + 3, ys[j + 1] - 2
            if white[ya:yb, xa:xb].mean() > 0.7:
                out.append(rect(xs[i], ys[j], xs[i + 1] - xs[i], ys[j + 1] - ys[j], WHITE))
    # white grid lines
    left_x = [48, 103, 158, 213, 268, 323, 379, 434, 490, 545]
    right_x = [594, 649, 704, 759, 814, 870, 925, 980, 1035, 1090]
    for xlist in (left_x, right_x):
        for x in xlist:
            out.append(rect(x - 1.5, 41, 3, 763, WHITE))
    for y in ys:
        out.append(rect(48, y - 1.5, 497, 3, WHITE))
        out.append(rect(594, y - 1.5, 496, 3, WHITE))
    out.append(text(290, 841, "(a)", 14, "middle"))
    out.append(text(835, 841, "(b)", 14, "middle"))
    return svg(1136, 844, "\n".join(out))


def build_benguela():
    im = Image.open(PAR / "parallel_mpi_noland_benguela.png").convert("RGB")
    arr = np.array(im)
    x0, x1, y0, y1 = 70, 380, 57, 346
    crop = arr[y0:y1, x0:x1].copy()
    r, g, b = crop[:, :, 0].astype(int), crop[:, :, 1].astype(int), crop[:, :, 2].astype(int)
    # Remove red rank labels before quantizing the bathymetry field.
    red = (r > 150) & (g < 130) & (b < 130) & (r > g + 50)
    mask = red.copy()
    for _ in range(2):
        m2 = mask.copy()
        m2[1:, :] |= mask[:-1, :]
        m2[:-1, :] |= mask[1:, :]
        m2[:, 1:] |= mask[:, :-1]
        m2[:, :-1] |= mask[:, 1:]
        mask = m2
    H, W = mask.shape
    for _ in range(50):
        if not mask.any():
            break
        ys, xs = np.where(mask)
        ups = []
        for y, x in zip(ys, xs):
            vals = [crop[y + dy, x + dx] for dy, dx in ((-1, 0), (1, 0), (0, -1), (0, 1))
                    if 0 <= y + dy < H and 0 <= x + dx < W and not mask[y + dy, x + dx]]
            if vals:
                ups.append((y, x, np.mean(vals, axis=0).astype(np.uint8)))
        if not ups:
            break
        for y, x, v in ups:
            crop[y, x] = v
            mask[y, x] = False
    qim = Image.fromarray(crop).quantize(colors=16, method=Image.MEDIANCUT, dither=Image.NONE)
    pal = np.array(qim.getpalette()[:48]).reshape(-1, 3)
    idx = np.array(qim)
    out = [rect(0, 0, 512, 395, WHITE)]
    # vectorized field polygons
    for ci in range(len(pal)):
        m = idx == ci
        if not m.any():
            continue
        d = loop_paths(m, x0, y0, 0.5, 1.0)
        if d:
            col = "#%02x%02x%02x" % tuple(int(v) for v in pal[ci])
            out.append(f'<path fill="{col}" fill-rule="evenodd" d="{d}"/>')
    # axes frame
    out.append(rect_outline(70, 57, 310, 289, BLACK, 2))
    # axis ticks and labels
    for lon in range(8, 23, 2):
        x = 70 + (lon - 8) / 14.0 * 310
        out.append(rect(x - 0.8, 346, 1.6, 6, BLACK))
        out.append(text(x, 369, str(lon), 14, "middle"))
    for lat in range(-38, -25, 2):
        y = 346 - (lat + 38) / 12.0 * 289
        out.append(rect(63, y - 0.8, 7, 1.6, BLACK))
        out.append(text(58, y + 5, str(lat), 14, "end"))
    out.append(text(225, 42, "Bathymetry (m)", 18, "middle"))
    out.append(text(225, 389, "Longitude", 16, "middle"))
    out.append(text(22, 202, "Latitude", 16, "middle").replace(
        "<text ", '<text transform="rotate(-90 22 202)" '))
    # colorbar sampled from original
    for y in range(57, 346, 4):
        col = arr[min(y + 2, 345), 407]
        out.append(rect(400, y, 14, min(4, 346 - y), "#%02x%02x%02x" % tuple(int(v) for v in col)))
    out.append(rect_outline(400, 57, 14, 289, BLACK, 2))
    for val in range(0, 5401, 600):
        y = 346 - val / 6000.0 * 289
        out.append(rect(414, y - 0.8, 6, 1.6, BLACK))
        out.append(text(424, y + 5, str(val), 14, "start"))
    # red rank labels (positions taken from the original image)
    red_rows = [
        (84, [82, 116, 160, 205, 249], [28, 29, 30, 31, 32]),
        (140, [82, 116, 160, 205, 250, 294], [22, 23, 24, 25, 26, 27]),
        (202, [83, 116, 160, 205, 250, 294], [16, 17, 18, 19, 20, 21]),
        (261, [82, 116, 160, 204, 249, 294, 339, 368], [8, 9, 10, 11, 12, 13, 14, 15]),
        (317, [83, 116, 161, 205, 251, 294, 338, 368], [0, 1, 2, 3, 4, 5, 6, 7]),
    ]
    for baseline, centers, labels in red_rows:
        for x, lab in zip(centers, labels):
            out.append(text(x, baseline, str(lab), 14, "middle", "#ff2000", weight="bold"))
    return svg(512, 395, "\n".join(out))


def main():
    outputs = {
        "parallel_local_global.svg": build_local_global(),
        "parallel_mpi_decomp.svg": build_decomp(),
        "parallel_mpi_exchange1.svg": build_exchange_final(),
        "parallel_mpi_index.svg": build_index(),
    }
    # The two map SVGs were vectorized once from the original PNGs; the PNGs
    # are removed after replacement, so regeneration is skipped if absent.
    if (PAR / "parallel_mpi_noland_atlantic.png").is_file():
        outputs["parallel_mpi_noland_atlantic.svg"] = build_atlantic()
    else:
        print("skip parallel_mpi_noland_atlantic.svg: original PNG not present")
    if (PAR / "parallel_mpi_noland_benguela.png").is_file():
        outputs["parallel_mpi_noland_benguela.svg"] = build_benguela()
    else:
        print("skip parallel_mpi_noland_benguela.svg: original PNG not present")
    for name, content in outputs.items():
        path = PAR / name
        path.write_text(content, encoding="utf-8")
        print(f"wrote {path.relative_to(SOURCE)} ({len(content)} bytes)")


if __name__ == "__main__":
    main()
