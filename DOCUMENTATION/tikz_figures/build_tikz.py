#!/usr/bin/env python3
"""Build DOCUMENTATION/source SVG figures from the TikZ sources in
DOCUMENTATION/tikz_figures/.

Each ``tikz_figures/<relpath>.tex`` compiles to ``source/<relpath>.svg``.
The output is reproducible: lualatex runs with SOURCE_DATE_EPOCH=0 and UTC,
pdftocairo emits deterministic SVG, and a fixed provenance comment (no
timestamps) is added. Each source must declare ``% svg-size: WxH`` and use a
TikZ bounding box matching that size; the SVG root width/height are rewritten
to W/H (unitless pixels) so existing RST :scale:/:width: options keep working.

Requirements: lualatex (TeX Live with tikz/pgfplots/unicode-math) and
pdftocairo (poppler-utils).
"""
from __future__ import annotations

import argparse
import difflib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TIKZ_DIR = Path(__file__).resolve().parent
DOC_DIR = TIKZ_DIR.parent
SOURCE_DIR = DOC_DIR / "source"
PREAMBLE = TIKZ_DIR / "preamble.tex"
SKIP_NAMES = {"preamble.tex"}

SIZE_RE = re.compile(r"^%\s*svg-size:\s*(\d+)x(\d+)\s*$", re.M)
SVG_ROOT_RE = re.compile(r"<svg\b[^>]*>", re.S)
PROVENANCE = (
    "<!-- Generated from tikz_figures/{rel} by tikz_figures/build_tikz.py; "
    "do not edit by hand. -->"
)


def collect_sources(only=None):
    out = []
    for tex in sorted(TIKZ_DIR.rglob("*.tex")):
        rel = tex.relative_to(TIKZ_DIR).as_posix()
        if rel in SKIP_NAMES or tex.name.startswith("_"):
            continue
        if only:
            key = only[:-4] if only.endswith(".tex") else only
            if key not in (rel[:-4], tex.stem, rel):
                continue
        out.append((tex, rel))
    if only and not out:
        available = ", ".join(
            r[:-4] for _, r in _all_sources()
        )
        raise SystemExit(f"no TikZ source matches {only!r}; available: {available}")
    return out


def _all_sources():
    return [
        (tex, tex.relative_to(TIKZ_DIR).as_posix())
        for tex in sorted(TIKZ_DIR.rglob("*.tex"))
        if tex.relative_to(TIKZ_DIR).as_posix() not in SKIP_NAMES
        and not tex.name.startswith("_")
    ]


def read_svg_size(tex_text, rel):
    m = SIZE_RE.search(tex_text)
    if not m:
        raise RuntimeError(f"{rel}: missing '% svg-size: WxH' header comment")
    return int(m.group(1)), int(m.group(2))


def _tex_env():
    env = dict(os.environ)
    env["SOURCE_DATE_EPOCH"] = "0"
    env["FORCE_SOURCE_DATE"] = "1"
    env["TZ"] = "UTC"
    existing = env.get("TEXINPUTS", "")
    # trailing separator keeps the default TeX search path
    env["TEXINPUTS"] = (
        f"{TIKZ_DIR}{os.pathsep}{existing}{os.pathsep}"
        if existing
        else f"{TIKZ_DIR}{os.pathsep}"
    )
    return env


def normalize_svg(svg, rel, w, h):
    if "<image" in svg:
        raise RuntimeError(f"{rel}: generated SVG contains a raster <image> element")
    m = SVG_ROOT_RE.search(svg)
    if not m:
        raise RuntimeError(f"{rel}: generated SVG has no <svg> root element")
    root = m.group(0)
    new_root = root
    for attr, val in (("width", w), ("height", h)):
        new_root, n = re.subn(
            rf'\b{attr}="[^"]*"', f'{attr}="{val}"', new_root, count=1
        )
        if not n:
            raise RuntimeError(f"{rel}: generated SVG has no {attr} attribute")
    vb = re.search(r'\bviewBox="([^"]*)"', new_root)
    if not vb:
        raise RuntimeError(f"{rel}: generated SVG has no viewBox")
    try:
        vals = [float(v) for v in vb.group(1).replace(",", " ").split()]
    except ValueError:
        vals = []
    # TeX pt vs PDF bp rounding means the viewBox is only proportional to WxH;
    # the aspect ratio must match the declared svg-size (the width/height
    # attributes above rescale the viewBox to the nominal pixel size).
    if (
        len(vals) != 4
        or vals[2] <= 0
        or vals[3] <= 0
        or abs((vals[2] / vals[3]) / (w / h) - 1.0) > 0.01
    ):
        raise RuntimeError(
            f"{rel}: viewBox {vb.group(1)!r} does not match the aspect ratio of "
            f"'% svg-size: {w}x{h}'; make the TikZ bounding box match the declared size"
        )
    svg = svg[: m.start()] + new_root + svg[m.end() :]
    comment = PROVENANCE.format(rel=rel)
    if svg.startswith("<?xml"):
        end = svg.find("?>") + 2
        svg = svg[:end] + "\n" + comment + svg[end:]
    else:
        svg = comment + "\n" + svg
    if not svg.endswith("\n"):
        svg += "\n"
    return svg


def compile_one(tex_path, rel):
    tex_text = tex_path.read_text(encoding="utf-8")
    w, h = read_svg_size(tex_text, rel)
    env = _tex_env()
    with tempfile.TemporaryDirectory(prefix="tikz_build_") as td:
        tmp = Path(td)
        shutil.copyfile(tex_path, tmp / "figure.tex")
        cmd = [
            "lualatex",
            "-interaction=nonstopmode",
            "-halt-on-error",
            "figure.tex",
        ]
        proc = subprocess.run(cmd, cwd=tmp, env=env, capture_output=True, text=True)
        pdf = tmp / "figure.pdf"
        if proc.returncode != 0 or not pdf.is_file():
            tail = "\n".join(proc.stdout.splitlines()[-40:])
            raise RuntimeError(
                f"{rel}: lualatex failed (exit {proc.returncode})\n{tail}"
            )
        proc = subprocess.run(
            ["pdftocairo", "-svg", "figure.pdf", "figure.svg"],
            cwd=tmp,
            env=env,
            capture_output=True,
            text=True,
        )
        out = tmp / "figure.svg"
        if proc.returncode != 0 or not out.is_file():
            raise RuntimeError(
                f"{rel}: pdftocairo failed (exit {proc.returncode})\n{proc.stderr}"
            )
        svg = out.read_text(encoding="utf-8")
    return normalize_svg(svg, rel, w, h)


def output_path(rel):
    return SOURCE_DIR / Path(rel).with_suffix(".svg")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", help="build only one figure (stem or relative path)")
    ap.add_argument(
        "--check",
        action="store_true",
        help="check that committed SVGs match the TikZ sources",
    )
    ap.add_argument("--jobs", type=int, default=1, help="parallel builds")
    args = ap.parse_args()

    for tool in ("lualatex", "pdftocairo"):
        if shutil.which(tool) is None:
            print(f"missing required tool: {tool}", file=sys.stderr)
            return 1

    sources = collect_sources(args.only)

    def work(item):
        tex_path, rel = item
        return rel, compile_one(tex_path, rel)

    failures = 0
    results = {}
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = [pool.submit(work, item) for item in sources]
        for fut in futures:
            try:
                rel, svg = fut.result()
                results[rel] = svg
            except Exception as exc:  # noqa: BLE001
                failures += 1
                print(f"FAIL {exc}", file=sys.stderr)

    for rel in sorted(results):
        svg = results[rel]
        out = output_path(rel)
        if args.check:
            if not out.is_file():
                failures += 1
                print(f"MISSING {out.relative_to(DOC_DIR).as_posix()}")
                continue
            old = out.read_text(encoding="utf-8")
            if old == svg:
                print(f"OK {out.relative_to(DOC_DIR).as_posix()}")
            else:
                failures += 1
                print(f"STALE {out.relative_to(DOC_DIR).as_posix()}")
                diff = list(
                    difflib.unified_diff(
                        old.splitlines(),
                        svg.splitlines(),
                        fromfile="on disk",
                        tofile="generated",
                        lineterm="",
                    )
                )
                for line in diff[:30]:
                    print("  " + line)
                if len(diff) > 30:
                    print(f"  ... ({len(diff) - 30} more diff lines)")
        else:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text(svg, encoding="utf-8")
            print(f"Wrote {out.relative_to(DOC_DIR).as_posix()}")

    if failures:
        print(f"{failures} failure(s)", file=sys.stderr)
        return 1
    if args.check:
        print("All TikZ SVGs are up to date")
    return 0


if __name__ == "__main__":
    sys.exit(main())
