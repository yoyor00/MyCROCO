#!/usr/bin/env python3
"""Hand-authored SVG diagrams: SUBMASSBALANCE grids and timestepping schematics.

All shapes are solid fills (no strokes/patterns) for reliable ImageMagick/Sphinx
rendering. Writes SVGs beside the original bitmaps under DOCUMENTATION/source/.
"""
import math
from pathlib import Path

from generate_schematics import (
    BLACK, WHITE, ORANGE, _measure, angle_label, arrow_poly, bracket_text, circle_ring,
    curve_ribbon, dashed_line, ellipse_ring, h_arrow, line, overline_label, rect,
    rect_outline, ribbon_arrow, sample_cubic, svg, text, v_arrow,
)

TOOLS_DIR = Path(__file__).resolve().parent
SOURCE = TOOLS_DIR.parent.parent / "source"

NAVY = "#000080"
ORANGE_LINE = "#ff8500"
ORANGE_TEXT = "#ff6600"
ARROW_RED = "#b8412c"
GRID_GRAY = "#595959"
RED = "#cc0000"


def thin_arrow(x1, y1, x2, y2, color, sw=3.5, hw=10, hl=11):
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy) or 1.0
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    bx, by = x2 - ux * hl, y2 - uy * hl
    out = [line(x1, y1, bx, by, color, sw)]
    out.append(arrow_poly([(x2, y2), (bx + px * hw / 2, by + py * hw / 2),
                           (bx - px * hw / 2, by - py * hw / 2)], color))
    return "\n".join(out)


def double_arrow(x1, y1, x2, y2, color, sw=3.5, hw=10, hl=10):
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy) or 1.0
    ux, uy = dx / L, dy / L
    px, py = -uy, ux
    out = [line(x1 + ux * hl, y1 + uy * hl, x2 - ux * hl, y2 - uy * hl, color, sw)]
    out.append(arrow_poly([(x2, y2), (x2 - ux * hl + px * hw / 2, y2 - uy * hl + py * hw / 2),
                           (x2 - ux * hl - px * hw / 2, y2 - uy * hl - py * hw / 2)], color))
    out.append(arrow_poly([(x1, y1), (x1 + ux * hl + px * hw / 2, y1 + uy * hl + py * hw / 2),
                           (x1 + ux * hl - px * hw / 2, y1 + uy * hl - py * hw / 2)], color))
    return "\n".join(out)


def sub_label(x, y, main, sub, size=20, color=NAVY, anchor="start"):
    out = text(x, y, main, size, anchor, color, style="italic")
    sub_size = 0.65 * size
    w = _measure(main, size, True)
    out += "\n" + text(x + w + 0.5, y + 0.28 * size, sub, sub_size, anchor, color)
    return out


def _grid(xs, ys, color=GRID_GRAY, width=1.4):
    out = []
    for x in xs:
        out.append(line(x, ys[0], x, ys[-1], color, width))
    for y in ys:
        out.append(line(xs[0], y, xs[-1], y, color, width))
    return "\n".join(out)


def _dot(cx, cy, r=8):
    return f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="{NAVY}"/>'


def submassbalance_ex():
    b = []
    b.append(rect_outline(20, 52, 976, 391, BLACK, 4))
    b.append(text(31, 38, "SUBMASSBALANCE examples", 26))
    b.append(text(224, 108, "OPEN LINE", 20, "middle"))
    b.append(text(719, 108, "CLOSED SUB-DOMAIN", 20, "middle"))
    # left grid
    lxs = [106, 157, 210, 262, 316]
    lys = [150, 202, 253, 306, 359]
    b.append(_grid(lxs, lys))
    for cx, cy in [(134, 178), (186, 178), (239, 178), (290, 178),
                   (290, 230), (290, 284), (290, 337)]:
        b.append(_dot(cx, cy))
    # orange line
    b.append(rect(106, 193, 262 - 106 + 5, 10, ORANGE_LINE))
    b.append(rect(257, 193, 10, 359 - 193, ORANGE_LINE))
    # arrows
    for x in (133, 184, 238):
        b.append(thin_arrow(x, 192, x, 218, ARROW_RED))
    for y in (230, 284, 336):
        b.append(thin_arrow(272, y, 246, y, ARROW_RED))
    # numbers
    for y, lab in [(184, "5"), (236, "4"), (289, "3"), (344, "2")]:
        b.append(text(85, y, lab, 24, "middle", NAVY))
    for x, lab in [(128, "2"), (182, "3"), (232, "4"), (288, "5")]:
        b.append(text(x, 394, lab, 24, "middle", NAVY))
    for x, y in [(83, 138), (86, 384), (339, 384)]:
        b.append(text(x, y, "...", 20, "middle", NAVY))
    # orange examples left
    b.append(text(394, 197, "2 5 5 N", 20, "start", ORANGE_TEXT))
    b.append(text(394, 230, "5 5 2 E", 20, "start", ORANGE_TEXT))

    # right grid
    rxs = [593, 644, 697, 750, 803]
    rys = [143, 194, 247, 300, 353]
    b.append(_grid(rxs, rys))
    for cx, cy in [(669, 168), (722, 168), (670, 222), (724, 220), (774, 220),
                   (671, 273), (724, 275), (774, 274)]:
        b.append(_dot(cx, cy))
    # stepped orange boundary
    b.append(rect(644, 190, 697 - 644 + 5, 9, ORANGE_LINE))
    b.append(rect(693, 190, 9, 247 - 190 + 5, ORANGE_LINE))
    b.append(rect(693, 243, 750 - 693 + 5, 9, ORANGE_LINE))
    b.append(rect(746, 243, 9, 300 - 243 + 5, ORANGE_LINE))
    b.append(rect(644, 296, 750 - 644 + 5, 9, ORANGE_LINE))
    b.append(rect(640, 190, 9, 300 - 190 + 5, ORANGE_LINE))
    # arrows right panel
    b.append(thin_arrow(724, 239, 724, 267, ARROW_RED))
    b.append(thin_arrow(670, 185, 670, 213, ARROW_RED))
    b.append(thin_arrow(634, 220, 663, 220, ARROW_RED))
    b.append(thin_arrow(707, 220, 679, 220, ARROW_RED))
    b.append(thin_arrow(635, 273, 664, 273, ARROW_RED))
    b.append(thin_arrow(672, 310, 672, 281, ARROW_RED))
    b.append(thin_arrow(722, 310, 722, 281, ARROW_RED))
    b.append(thin_arrow(759, 274, 731, 274, ARROW_RED))
    for y, lab in [(176, "5"), (228, "4"), (281, "3"), (336, "2")]:
        b.append(text(572, y, lab, 24, "middle", NAVY))
    for x, lab in [(616, "2"), (669, "3"), (720, "4"), (775, "5")]:
        b.append(text(x, 387, lab, 24, "middle", NAVY))
    for x, y in [(570, 131), (573, 377), (826, 377)]:
        b.append(text(x, y, "...", 20, "middle", NAVY))
    # orange list right
    for i, lab in enumerate(["3 5 3 S", "5 3 4 E", "5 4 4 N", "4 4 5 E", "4 3 5 N", "3 5 3 W"]):
        b.append(text(855, 178 + i * 33, lab, 20, "start", ORANGE_TEXT))
    return svg(1015, 462, "\n".join(b))


def submassbalance_lines_def():
    b = []
    b.append(rect_outline(18, 52, 1145, 368, BLACK, 4))
    b.append(text(26, 37, "SUBMASSBALANCE lines definitions", 24))
    # left grid
    lxs = [107, 158, 211, 263, 316]
    lys = [130, 180, 234, 286, 339]
    b.append(_grid(lxs, lys))
    for cx in (132, 184, 237, 290):
        b.append(_dot(cx, 207))
    # orange line at y=233
    b.append(rect(107, 228, 316 - 107 + 5, 9, ORANGE_LINE))
    for x in (132, 184, 237):
        b.append(double_arrow(x, 213, x, 252, ARROW_RED, 3.5, 9, 9))
    for y, lab in [(163, "5"), (215, "4"), (268, "3"), (323, "2")]:
        b.append(text(85, y, lab, 24, "middle", NAVY))
    for x, lab in [(131, "2"), (185, "3"), (235, "4"), (291, "5")]:
        b.append(text(x, 371, lab, 24, "middle", NAVY))
    for x, y in [(84, 118), (86, 363), (342, 361)]:
        b.append(text(x, y, "...", 20, "middle", NAVY))
    b.append(text(58, 219, "j", 22, "middle", ARROW_RED, style="italic"))
    b.append(sub_label(116, 264, "i", "start", 22, ARROW_RED))
    b.append(sub_label(280, 264, "i", "end", 22, ARROW_RED))
    # headers and direction examples left
    b.append(text(330, 127, "Example", 20))
    b.append(text(476, 127, "Direction", 20))
    b.append(text(362, 173, "2 5 4 N", 20, "start", ORANGE_TEXT))
    b.append(text(362, 240, "or", 20, "start", ORANGE_TEXT))
    b.append(text(362, 307, "2 5 4 S", 20, "start", ORANGE_TEXT))
    b.append(v_arrow(515, 150, 200, ORANGE_TEXT, 4, 14))
    b.append(text(537, 172, ">0", 18, "start", ORANGE_TEXT))
    b.append(v_arrow(515, 331, 272, ORANGE_TEXT, 4, 14))
    b.append(text(536, 307, ">0", 18, "start", ORANGE_TEXT))

    # right grid
    rxs = [644, 694, 747, 800, 853]
    rys = [130, 181, 234, 287, 340]
    b.append(_grid(rxs, rys))
    for cy in (156, 209, 262, 315):
        b.append(_dot(774, cy))
    b.append(rect(743, 181, 9, 340 - 181, ORANGE_LINE))
    for y in (209, 262, 315):
        b.append(double_arrow(722, y, 772, y, ARROW_RED, 3.5, 9, 9))
    for y, lab in [(163, "5"), (215, "4"), (268, "3"), (323, "2")]:
        b.append(text(622, y, lab, 24, "middle", NAVY))
    for x, lab in [(666, "2"), (720, "3"), (771, "4"), (826, "5")]:
        b.append(text(x, 374, lab, 24, "middle", NAVY))
    for x, y in [(621, 118), (623, 363), (877, 364)]:
        b.append(text(x, y, "...", 20, "middle", NAVY))
    b.append(sub_label(805, 170, "j", "end", 22, ARROW_RED))
    b.append(sub_label(808, 329, "j", "start", 22, ARROW_RED))
    b.append(text(772, 402, "i", 22, "middle", ARROW_RED, style="italic"))
    # headers and direction examples right
    b.append(text(860, 127, "Example", 20))
    b.append(text(1024, 127, "Direction", 20))
    b.append(text(903, 178, "4 2 5 E", 20, "start", ORANGE_TEXT))
    b.append(text(904, 245, "or", 20, "start", ORANGE_TEXT))
    b.append(text(903, 312, "4 2 5 W", 20, "start", ORANGE_TEXT))
    b.append(h_arrow(1068, 1009, 170, ORANGE_TEXT, 4, 14))
    b.append(text(1078, 178, ">0", 18, "start", ORANGE_TEXT))
    b.append(h_arrow(1013, 1072, 303, ORANGE_TEXT, 4, 14))
    b.append(text(1085, 311, ">0", 18, "start", ORANGE_TEXT))
    return svg(1187, 441, "\n".join(b))


# ---------------------------------------------------------------------------
# timestepping schematics
# ---------------------------------------------------------------------------

LIGHT = "#d9d9d9"
MID = "#b3b3b3"
DGRAY = "#8c8c8c"


def _block_arrow_v(x, y0, y1, shaft_w, head_w, head_len, fill):
    sgn = 1 if y1 > y0 else -1
    yb = y1 - sgn * head_len
    pts = [(x - shaft_w / 2, y0), (x - shaft_w / 2, yb), (x - head_w / 2, yb),
           (x, y1), (x + head_w / 2, yb), (x + shaft_w / 2, yb), (x + shaft_w / 2, y0)]
    return arrow_poly(pts, fill)


def _histogram():
    b = []
    b.append(line(335, 25, 335, 265, BLACK, 2))
    b.append(line(335, 263, 985, 263, BLACK, 2))
    n_left = 27
    for i in range(n_left):
        xa = 340 + i * 11.0
        t = i / (n_left - 1)
        h = 6 + 92 * (t ** 1.5)
        b.append(dashed_line(xa, 263, xa, 263 - h, "#404040", 1.2, 4, 3))
        b.append(dashed_line(xa, 263 - h, xa + 10, 263 - h, "#404040", 1.2, 4, 3))
        b.append(dashed_line(xa + 10, 263 - h, xa + 10, 263, "#404040", 1.2, 4, 3))
    x0 = 340 + n_left * 11.0
    n_right = 26
    for i in range(n_right):
        xa = x0 + i * 11.0
        t = i / (n_right - 1)
        if t < 0.72:
            h = 92 + (250 - 92) * (t / 0.72) ** 1.3
        else:
            h = 250 - (250 - 55) * ((t - 0.72) / 0.28) ** 1.5
        b.append(rect(xa, 263 - h, 10, h, LIGHT))
        b.append(rect_outline(xa, 263 - h, 10, h, "#404040", 1))
    b.append(angle_label(470, 96, 2, 32))
    b.append(angle_label(690, 54, 1, 32))
    b.append(text(290, 297, "m=0", 26, "middle"))
    b.append(text(760, 297, "m=M", 26, "middle", style="italic"))
    return b


def _axes():
    b = []
    # upper (u,v) axis
    b.append(line(20, 662, 1000, 662, BLACK, 2))
    b.append(circle_ring(565, 662, 30, BLACK, 2, fill="#a6a6a6"))
    # lower (T,S) axis
    b.append(line(20, 825, 1000, 825, BLACK, 2))
    b.append(circle_ring(565, 825, 30, BLACK, 2, fill="#a6a6a6"))
    for ay in (662, 825):
        # 2-gamma markers
        b.append(line(95, ay - 38, 95, ay + 30, BLACK, 2))
        b.append(line(165, ay - 38, 165, ay + 30, BLACK, 2))
        b.append(h_arrow(45, 95, ay - 25, BLACK, 2, 8))
        b.append(h_arrow(215, 165, ay - 25, BLACK, 2, 8))
        b.append(text(130, ay - 10, "2\u03b3", 28, "middle", style="italic"))
        for k in range(3):
            b.append(dashed_line(95, ay - 15 + k * 10, 40, ay + 5 + k * 8, BLACK, 1.2, 6, 5))
            b.append(dashed_line(165, ay - 15 + k * 10, 220, ay + 5 + k * 8, BLACK, 1.2, 6, 5))
    for ay, dy in [(662, 52), (825, 52)]:
        for x, lab in [(85, "n-1/2"), (325, "n"), (565, "n+1/2"), (815, "n+1")]:
            b.append(text(x, ay + dy, lab, 24, "middle"))
    return b


def _curved_arrows():
    b = []
    # light gray arcs from n to n-1/2 (upper and lower)
    for ay in (662, 825):
        pts = sample_cubic((350, ay - 12), (290, ay - 70), (210, ay - 75), (170, ay - 20), 20)
        b.append(ribbon_arrow(pts, 34, LIGHT, 50, 64))
    # medium arcs from n to n+1 (upper and lower)
    for ay in (662, 825):
        pts = sample_cubic((255, ay + 38), (380, ay + 58), (560, ay + 58), (800, ay + 12), 26)
        b.append(ribbon_arrow(pts, 34, DGRAY, 50, 64))
    # coupling arrows between n+1/2 nodes and upper right
    pts = sample_cubic((575, 655), (610, 620), (650, 590), (690, 570), 16)
    b.append(ribbon_arrow(pts, 28, MID, 44, 56))
    pts = sample_cubic((575, 818), (615, 785), (655, 755), (695, 735), 16)
    b.append(ribbon_arrow(pts, 28, MID, 44, 56))
    return b


def _mid_arrows():
    b = []
    # rhs2D down arrow
    b.append(_block_arrow_v(335, 300, 462, 28, 62, 44, "#b3b3b3"))
    b.append(overline_label(305, 368, "rhs2D(\u016b,v)", 24, bars=(8,)))
    # 4 up arrows near m=0..M
    for i, (x, top) in enumerate([(505, 335), (530, 320), (555, 305), (580, 295)]):
        b.append(_block_arrow_v(x, 425, top, 22, 40, 30, LIGHT))
        b.append(rect_outline(x - 11, top + 30, 22, 425 - top - 30, "#808080", 1))
    # right tall arrows: up (light) and down (gray)
    for i in range(2):
        x = 665 + i * 32
        pts = sample_cubic((x + 20, 600), (x + 10, 520), (x, 420), (x - 15, 330), 20)
        b.append(ribbon_arrow(pts, 30, LIGHT, 44, 56))
    for i in range(2):
        x = 790 + i * 32
        pts = sample_cubic((x - 8, 330), (x - 2, 430), (x + 4, 520), (x + 12, 600), 20)
        b.append(ribbon_arrow(pts, 30, "#999999", 44, 56))
    b.append(bracket_text(620, 560, "\u016a,V", 2, 24, bars=(2,)))
    b.append(bracket_text(770, 478, "\u03b6,\u016a,V", 1, 24, bars=(0, 4)))
    # AB3 dashed line
    b.append(dashed_line(25, 447, 600, 447, BLACK, 1.8, 9, 6))
    b.append(text(42, 425, "AB3\u2013type forward", 18))
    b.append(text(42, 470, "extrapolation", 18))
    b.append(text(330, 442, "**", 26, "middle", weight="bold"))
    for x in range(395, 525, 26):
        b.append(text(x, 442, ">", 24, "middle", weight="bold"))
    b.append(text(565, 442, "**", 26, "middle", weight="bold"))
    # left labels
    b.append(overline_label(250, 505, "\u03c1, \u03c1*", 22, anchor="middle", bars=(0,)))
    b.append(text(310, 530, "\u222brhs(u,v)dz", 24, "start"))
    b.append(text(20, 555, "Baroclinic", 26))
    b.append(text(20, 595, "mode", 26))
    # right labels
    b.append(text(905, 650, "u, v", 40, "start", style="italic"))
    b.append(text(905, 815, "T, S", 40, "start", style="italic"))
    b.append(text(700, 790, "u, v", 22, "start", style="italic"))
    b.append(text(736, 781, "n+1", 14, "start"))
    return b


def _timestepping_base():
    b = []
    b.append(text(28, 92, "Barotropic", 26))
    b.append(text(28, 132, "mode", 26))
    b += _histogram()
    b += _mid_arrows()
    b += _curved_arrows()
    b += _axes()
    return b


def _red_ellipse(cx, cy, rx, ry, lines, size=20):
    out = [ellipse_ring(cx, cy, rx, ry, RED, 4)]
    n = len(lines)
    y0 = cy - (n - 1) * size * 0.6
    for i, s in enumerate(lines):
        out.append(text(cx, y0 + i * size * 1.2 + size * 0.35, s, size, "middle", RED, weight="bold"))
    return "\n".join(out)


def build():
    out = {}
    # timestepping schematics are excluded from conversion; keep original PNGs.
    out["model/figures/substance/submassbalance_ex.svg"] = submassbalance_ex()
    out["model/figures/substance/submassbalance_lines_def.svg"] = submassbalance_lines_def()
    return out


def main():
    outputs = build()
    for rel, content in outputs.items():
        path = SOURCE / rel
        path.write_text(content, encoding="utf-8")
        print(f"wrote {path.relative_to(SOURCE)} ({len(content)} bytes)")
    print(f"{len(outputs)} SVG(s) written")


if __name__ == "__main__":
    main()
