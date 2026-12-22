#!/usr/bin/env python3
"""Vectorize the remaining top-level and substance figures into fill-only SVGs.

Uses a fixed per-figure colour palette and contour tracing (no embedded rasters,
no strokes/patterns) so the output renders reliably with ImageMagick/Sphinx.
Original PNGs are kept for the temporary review workflow; if a source PNG is
absent, generation is skipped.
"""
from collections import defaultdict
from pathlib import Path

import numpy as np
from PIL import Image

TOOLS_DIR = Path(__file__).resolve().parent
SOURCE = TOOLS_DIR.parent.parent / "source"
FIG = SOURCE / "model" / "figures"


def composite_white(path):
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, "white")
    bg.alpha_composite(im)
    return np.array(bg.convert("RGB")).astype(np.int32)


def map_palette(arr, colors):
    palette = np.array(colors, dtype=np.int32)
    flat = arr.reshape(-1, 3)
    idx = np.empty(len(flat), dtype=np.uint8)
    for i in range(0, len(flat), 500000):
        chunk = flat[i : i + 500000]
        d = ((chunk[:, None, :] - palette[None, :, :]) ** 2).sum(axis=2)
        idx[i : i + len(chunk)] = d.argmin(axis=1)
    return idx.reshape(arr.shape[:2]), palette


def trace(mask):
    H, W = mask.shape
    edges = []
    for yy in range(H):
        row = mask[yy]
        up = mask[yy - 1] if yy > 0 else None
        dn = mask[yy + 1] if yy < H - 1 else None
        for xx in range(W):
            if not row[xx]:
                continue
            X, Y = xx, yy
            if up is None or not up[xx]:
                edges.append(((X, Y), (X + 1, Y)))
            if xx == W - 1 or not row[xx + 1]:
                edges.append(((X + 1, Y), (X + 1, Y + 1)))
            if dn is None or not dn[xx]:
                edges.append(((X + 1, Y + 1), (X, Y + 1)))
            if xx == 0 or not row[xx - 1]:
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


def vectorize(path, colors, eps, min_area=2.0):
    arr = composite_white(path)
    H, W = arr.shape[:2]
    idx, palette = map_palette(arr, colors)
    parts = []
    for ci in range(len(palette)):
        if ci == 0:  # palette[0] is the white background
            continue
        mask = idx == ci
        if not mask.any():
            continue
        segs = []
        for loop in trace(mask):
            s = rdp(loop + [loop[0]], eps)
            if s[0] == s[-1]:
                s = s[:-1]
            if len(s) < 3:
                continue
            area = sum(s[i][0] * s[(i + 1) % len(s)][1] - s[(i + 1) % len(s)][0] * s[i][1] for i in range(len(s))) / 2
            if abs(area) < min_area:
                continue
            segs.append("M " + " L ".join(f"{x} {y}" for x, y in s) + " Z")
        if segs:
            col = "#%02x%02x%02x" % tuple(int(v) for v in palette[ci])
            parts.append(f'<path fill="{col}" fill-rule="evenodd" d="{" ".join(segs)}"/>')
    body = "\n".join(parts)
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
        f'width="{W}" height="{H}">\n'
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>\n{body}\n</svg>\n'
    )


SPECS = {
    "cpl_in_ww3.png": {
        "colors": [[255, 255, 255], [51, 100, 163], [0, 0, 0], [91, 91, 91], [207, 217, 230]],
        "eps": 0.8,
    },
    "filters.png": {
        "colors": [[255, 255, 255], [222, 222, 222], [153, 153, 153], [231, 146, 148], [120, 91, 92], [0, 0, 0]],
        "eps": 0.7,
    },
    "linearADV.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [127, 127, 127], [176, 176, 176], [0, 0, 255]],
        "eps": 0.7,
    },
    "linearADV_Co4.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [127, 127, 127], [176, 176, 176], [0, 0, 255]],
        "eps": 0.7,
    },
    "schema_MLD_BLT.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [91, 155, 213], [237, 125, 49], [127, 127, 127], [217, 217, 217]],
        "eps": 0.8,
    },
    "stogen_diag.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [128, 128, 128], [200, 200, 200], [220, 220, 220],
                   [237, 125, 49], [112, 173, 71], [91, 155, 213], [31, 122, 153], [51, 100, 163]],
        "eps": 1.2,
    },
    "timestepping.png": {
        "colors": [[255, 255, 255], [234, 235, 235], [209, 210, 210], [181, 182, 183], [149, 150, 150],
                   [83, 84, 84], [0, 0, 0], [204, 0, 0]],
        "eps": 1.0,
    },
    "timestepping_3Dequations.png": {
        "colors": [[255, 255, 255], [234, 235, 235], [209, 210, 210], [181, 182, 183], [149, 150, 150],
                   [83, 84, 84], [0, 0, 0], [204, 0, 0]],
        "eps": 1.0,
    },
    "timestepping_veltra_cpl.png": {
        "colors": [[255, 255, 255], [234, 235, 235], [209, 210, 210], [181, 182, 183], [149, 150, 150],
                   [83, 84, 84], [0, 0, 0], [204, 0, 0]],
        "eps": 1.0,
    },
    "timestepping_barotropic.png": {
        "colors": [[255, 255, 255], [234, 235, 235], [209, 210, 210], [181, 182, 183], [149, 150, 150],
                   [83, 84, 84], [0, 0, 0], [204, 0, 0]],
        "eps": 1.0,
    },
    "timestepping_baro_cpl.png": {
        "colors": [[255, 255, 255], [234, 235, 235], [209, 210, 210], [181, 182, 183], [149, 150, 150],
                   [83, 84, 84], [0, 0, 0], [204, 0, 0]],
        "eps": 1.0,
    },
    "substance/submassbalance_ex.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [255, 136, 11], [0, 0, 128], [128, 128, 128], [190, 177, 169]],
        "eps": 0.8,
    },
    "substance/submassbalance_lines_def.png": {
        "colors": [[255, 255, 255], [0, 0, 0], [255, 116, 7], [0, 0, 128], [128, 128, 128], [165, 165, 167]],
        "eps": 0.8,
    },
}


def main():
    for rel, spec in SPECS.items():
        src = FIG / rel
        out = src.with_suffix(".svg")
        if not src.is_file():
            print(f"skip {out.name}: source {rel} not present")
            continue
        svg = vectorize(src, spec["colors"], spec["eps"])
        out.write_text(svg, encoding="utf-8")
        print(f"wrote {out.relative_to(SOURCE)} ({len(svg)} bytes)")


if __name__ == "__main__":
    main()
