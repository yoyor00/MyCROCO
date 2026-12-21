#!/usr/bin/env python3
"""Validate SVG assets for the documentation review workflow.

Checks XML well-formedness, viewBox or width/height, absence of raster <image>
embeds, scripts and external URLs; reports text elements/fonts and file size.
With --render (or --render-only) rasterizes each SVG at 150 dpi via ImageMagick
to /tmp and verifies the output is non-empty.
"""
import argparse
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
SOURCE_DIR = TOOLS_DIR.parent / "source"
SVG_NS = "{http://www.w3.org/2000/svg}"


def local_name(tag):
    return tag.split("}", 1)[-1]


def check_one(path, render):
    errors = []
    warnings = []
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
        root = ET.fromstring(text)
    except Exception as exc:  # noqa: BLE001
        return [f"XML parse error: {exc}"], warnings, ""

    if local_name(root.tag) != "svg":
        errors.append(f"root element is <{local_name(root.tag)}>, not <svg>")
    if not (root.get("viewBox") or (root.get("width") and root.get("height"))):
        errors.append("missing viewBox and width/height")

    text_elems = 0
    fonts = set()
    for elem in root.iter():
        name = local_name(elem.tag)
        if name == "image":
            errors.append("embedded raster <image> element")
        elif name == "script":
            errors.append("embedded <script> element")
        elif name == "text":
            text_elems += 1
            if elem.get("font-family"):
                fonts.add(elem.get("font-family"))
        if name in ("g", "text") and elem.get("font-family"):
            fonts.add(elem.get("font-family"))
        for k, v in elem.attrib.items():
            lk = local_name(k)
            if lk in ("href", "src") and re.match(r"^(https?:)?//", v or ""):
                errors.append(f"external URL reference {v!r}")
            if re.search(r"url\(\s*['\"]?(https?:)?//", v or ""):
                errors.append(f"external URL in attribute {v!r}")
    if re.search(r"@import\s+", text) or re.search(r"url\(\s*['\"]?https?://", text):
        errors.append("external CSS/URL reference")
    if re.search(r"<\s*image\b", text):
        if "embedded raster <image> element" not in errors:
            errors.append("embedded raster <image> element")
    if "<!DOCTYPE" in text and "http" in text.split("<!DOCTYPE", 1)[1].split(">", 1)[0]:
        warnings.append("DOCTYPE references external DTD")

    info = (
        f"size={path.stat().st_size} bytes viewBox={root.get('viewBox', '-')} "
        f"texts={text_elems} fonts={','.join(sorted(fonts)) or '-'}"
    )

    if render:
        if not shutil.which("magick"):
            warnings.append("magick unavailable; render skipped")
        else:
            with tempfile.TemporaryDirectory(prefix="check_svg_") as td:
                out = Path(td) / (path.stem + ".png")
                cmd = ["magick", "-density", "150", str(path), str(out)]
                try:
                    subprocess.run(cmd, check=True, capture_output=True, timeout=120)
                    if not out.exists() or out.stat().st_size == 0:
                        errors.append("magick render produced empty output")
                    else:
                        info += f" rendered_png={out.stat().st_size} bytes"
                except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
                    errors.append(f"magick render failed: {exc}")
    return errors, warnings, info


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("paths", nargs="*", help="SVG paths (default: all SVGs under source/)")
    ap.add_argument("--render", action="store_true", help="rasterize with ImageMagick at 150 dpi")
    args = ap.parse_args()

    if args.paths:
        paths = []
        for p in args.paths:
            pp = Path(p)
            if not pp.is_file() and (SOURCE_DIR / p).is_file():
                pp = SOURCE_DIR / p
            paths.append(pp)
    else:
        paths = sorted(p for p in SOURCE_DIR.rglob("*.svg") if "_build" not in p.parts and "old" not in p.parts)
    if not paths:
        print("No SVG files found.")
        return 0

    failures = 0
    for path in paths:
        errors, warnings, info = check_one(path, args.render)
        status = "FAIL" if errors else "OK"
        try:
            rel = path.resolve().relative_to(SOURCE_DIR.resolve()).as_posix()
        except ValueError:
            rel = str(path)
        print(f"{status} {rel} {info}")
        for w in warnings:
            print(f"  WARN: {w}")
        for e in errors:
            print(f"  ERROR: {e}")
        if errors:
            failures += 1
    print(f"Checked {len(paths)} SVG(s), {failures} failure(s).")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
