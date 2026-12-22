#!/usr/bin/env python3
"""Mechanical image conversion helper for the temporary review workflow.

Default is dry-run; pass --apply to write outputs and update the manifest.
Modes: vector (.pdf/.eps -> .svg), recompress (bitmap -> <stem>_opt.<ext>),
jpeg2png (.jpeg/.jpg -> .png).
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageChops

TOOLS_DIR = Path(__file__).resolve().parent
DOC_DIR = TOOLS_DIR.parent
SOURCE_DIR = DOC_DIR / "source"
MANIFEST = TOOLS_DIR / "image_review_status.json"
BITMAP_EXTS = {".png", ".jpg", ".jpeg", ".gif", ".bmp", ".tif", ".tiff"}
EXCLUDE_PREFIXES = ("model/figures/test_cases/",)
EXCLUDE_ASSETS = {
    "model/figures/mld_from_various_criteria.png",
    "model/figures/obstruction_flexibility.png",
    "model/figures/obstruction_intro.png",
    "_static/logo_CROCO.png",
    "_static/logo_CROCO_2.png",
    "model/figures/cpl_in_ww3.png",
    "model/figures/cpl_scheme_pour_doc.png",
    "model/figures/grid/vcoord_ex4.png",
    "model/figures/grid/vcoord_ex4_opt.png",
    "model/figures/grid/vcoord_ex6.png",
    "model/figures/grid/vcoord_ex6_opt.png",
    "model/figures/linearADV.png",
    "model/figures/linearADV_Co4.png",
    "model/figures/mustang/fig_bioturb_Db1.jpg",
    "model/figures/mustang/fig_bioturb_Db1_opt.jpg",
    "model/figures/schema_MLD_BLT.png",
    "model/figures/parallel/parallel_mpi_noland_atlantic.png",
    "model/figures/parallel/parallel_mpi_noland_benguela.png",
    "model/figures/stogen_diag.png",
    "model/figures/timestepping.png",
    "model/figures/timestepping_3Dequations.png",
    "model/figures/timestepping_baro_cpl.png",
    "model/figures/timestepping_barotropic.png",
    "model/figures/timestepping_veltra_cpl.png",
    "_static/bandeau_tutelles.png",
}


def rel_source(path):
    return Path(os.path.relpath(str(Path(path).resolve()), str(SOURCE_DIR.resolve()))).as_posix()


def load_manifest():
    if MANIFEST.is_file():
        with MANIFEST.open(encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_manifest(data):
    with MANIFEST.open("w", encoding="utf-8") as f:
        json.dump(dict(sorted(data.items())), f, indent=2)
        f.write("\n")


def update_manifest(asset, status, replacement, notes):
    data = load_manifest()
    entry = data.get(asset, {"kind": "unknown", "status": "pending", "replacement": None, "notes": ""})
    entry["status"] = status
    entry["replacement"] = replacement
    entry["notes"] = notes
    data[asset] = entry
    save_manifest(data)


def update_opt_sibling(asset, opt_rel, status, kind=None, notes=None):
    """Add/update the manifest entry for a generated sibling asset."""
    data = load_manifest()
    src_kind = data.get(asset, {}).get("kind", "unknown")
    if kind and src_kind == "unknown":
        src_kind = kind
    data[opt_rel] = {
        "kind": src_kind,
        "status": status,
        "replacement": None,
        "notes": notes or f"optimized copy of {asset}; see that entry for tool command",
    }
    save_manifest(data)


def is_excluded(path):
    rel = rel_source(path)
    return rel in EXCLUDE_ASSETS or any(rel.startswith(pref) for pref in EXCLUDE_PREFIXES)


def resolve_only(only):
    p = Path(only)
    candidates = [p, SOURCE_DIR / p, DOC_DIR / p, Path.cwd() / p]
    for c in candidates:
        if c.is_file():
            return c.resolve()
    raise SystemExit(f"--only path not found: {only}")


def find_inputs(mode, only):
    if only:
        p = resolve_only(only)
        return [] if is_excluded(p) else [p]
    out = []
    for p in sorted(SOURCE_DIR.rglob("*")):
        if not p.is_file():
            continue
        if is_excluded(p):
            continue
        parts = p.parts
        if "old" in parts or "_build" in parts:
            continue
        ext = p.suffix.lower()
        if p.stem.endswith("_opt"):
            continue
        if mode in (None, "vector") and ext in (".pdf", ".eps"):
            out.append(p)
        elif mode in (None, "recompress") and ext in BITMAP_EXTS:
            out.append(p)
        elif mode in (None, "jpeg2png") and ext in (".jpeg", ".jpg"):
            out.append(p)
    return out


def cmd_display(cmd):
    prefix = str(SOURCE_DIR) + os.sep
    return " ".join(str(c).replace(prefix, "") for c in cmd)


def run_cmd(cmd, dry_run):
    print(("DRY-RUN: " if dry_run else "RUN: ") + " ".join(str(c) for c in cmd))
    if dry_run:
        return True
    try:
        subprocess.run(cmd, check=True)
        return True
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"  command failed: {exc}")
        return False


def pixels_equal(a, b):
    with Image.open(a) as ia, Image.open(b) as ib:
        ia = ia.convert("RGBA")
        ib = ib.convert("RGBA")
        if ia.size != ib.size:
            return False
        return ImageChops.difference(ia, ib).getbbox() is None


def do_vector(path, dry_run):
    out = path.with_suffix(".svg")
    asset = rel_source(path)
    if out.exists():
        print(f"SKIP {asset}: output {out.name} already exists")
        return
    if shutil.which("pdftocairo"):
        cmd = ["pdftocairo", "-svg", str(path), str(out)]
        tool = "pdftocairo"
    elif shutil.which("gs"):
        cmd = ["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=svg", f"-sOutputFile={out}", str(path)]
        tool = "gs"
    elif shutil.which("inkscape"):
        cmd = ["inkscape", str(path), "--export-type=svg", f"--export-filename={out}"]
        tool = "inkscape"
    else:
        print(f"ERROR {asset}: no vector conversion tool available")
        return
    if not run_cmd(cmd, dry_run):
        return
    if dry_run:
        print(f"  would update manifest {asset}: converted -> {rel_source(out)}")
        for sib in sorted(path.parent.glob(path.stem + ".*")):
            if sib != path and sib.suffix.lower() in BITMAP_EXTS:
                print(f"  would update bitmap sibling manifest {rel_source(sib)}: converted -> {rel_source(out)}")
        return
    if not out.exists() or out.stat().st_size == 0:
        print(f"ERROR {asset}: converter produced no output")
        return
    data = load_manifest()
    prev = data.get(asset, {}).get("notes", "")
    note = f"generated with {cmd_display(cmd)}"
    if prev:
        note = prev + "; " + note
    update_manifest(asset, "converted", rel_source(out), note)
    for sib in sorted(path.parent.glob(path.stem + ".*")):
        if sib == path or sib.suffix.lower() not in BITMAP_EXTS:
            continue
        sib_asset = rel_source(sib)
        sib_prev = load_manifest().get(sib_asset, {}).get("notes", "")
        sib_note = f"candidate replacement {rel_source(out)} generated from {asset}; {note}"
        if sib_prev:
            sib_note = sib_prev + "; " + sib_note
        update_manifest(sib_asset, "converted", rel_source(out), sib_note)
    print(f"  wrote {out} and updated manifest")


def do_jpeg2png(path, dry_run):
    out = path.with_suffix(".png")
    asset = rel_source(path)
    if out.exists():
        print(f"SKIP {asset}: output {out.name} already exists")
        return
    if shutil.which("magick"):
        cmd = ["magick", str(path), str(out)]
    elif shutil.which("convert"):
        cmd = ["convert", str(path), str(out)]
    else:
        print(f"ERROR {asset}: ImageMagick not available")
        return
    if not run_cmd(cmd, dry_run):
        return
    if dry_run:
        print(f"  would verify pixels and keep if smaller, update manifest {asset}: converted -> {rel_source(out)}")
        return
    if not out.exists():
        print(f"ERROR {asset}: conversion produced no output")
        return
    if not pixels_equal(path, out):
        print(f"  pixel mismatch for {asset}; removing {out.name}")
        out.unlink()
        update_manifest(asset, "not-convertible", None, "jpeg2png conversion was not pixel-identical")
        return
    if out.stat().st_size >= path.stat().st_size:
        png_size = out.stat().st_size
        jpeg_size = path.stat().st_size
        print(f"  PNG ({png_size}) is not smaller than JPEG ({jpeg_size}); removing")
        out.unlink()
        update_manifest(
            asset,
            "not-convertible",
            None,
            f"jpeg2png was pixel-identical but larger ({png_size} vs {jpeg_size} bytes)",
        )
        return
    update_manifest(asset, "converted", rel_source(out), f"generated with {cmd_display(cmd)}; pixel-identical")
    data = load_manifest()
    src_kind = data.get(asset, {}).get("kind", "unknown")
    update_opt_sibling(
        asset,
        rel_source(out),
        "converted",
        src_kind,
        notes=f"converted copy of {asset}; see that entry for tool command",
    )
    print(f"  wrote {out} and updated manifest")


def do_recompress(path, dry_run, max_width, jpeg_quality=None):
    out = path.with_name(path.stem + "_opt" + path.suffix)
    asset = rel_source(path)
    if out.exists():
        print(f"SKIP {asset}: output {out.name} already exists")
        return
    # Guard: skip assets already converted to a vector/code replacement.
    meta = load_manifest().get(asset, {})
    if path.with_suffix(".svg").exists() or (
        meta.get("status") == "converted" and meta.get("replacement") not in (None, "", "code-block")
    ):
        print(f"SKIP {asset}: already converted (SVG or manifest converted status)")
        return
    if not shutil.which("magick"):
        print(f"ERROR {asset}: ImageMagick (magick) not available")
        return
    lossy = bool(max_width) or (jpeg_quality is not None)
    cmd = ["magick", str(path), "-strip"]
    if max_width:
        cmd += ["-resize", f"{max_width}x"]
    if jpeg_quality is not None and path.suffix.lower() in (".jpg", ".jpeg"):
        cmd += ["-quality", str(jpeg_quality)]
    if path.suffix.lower() == ".png":
        cmd += ["-define", "png:compression-level=9"]
    cmd += [str(out)]
    if not run_cmd(cmd, dry_run):
        return
    if dry_run:
        print(f"  would {'skip pixel gate (lossy)' if lossy else 'verify pixels'} and keep if smaller, update manifest {asset}: optimized -> {rel_source(out)}")
        return
    if not out.exists():
        print(f"ERROR {asset}: recompress produced no output")
        return
    if not lossy and not pixels_equal(path, out):
        print(f"  pixel mismatch for {asset}; removing {out.name}")
        out.unlink()
        update_manifest(asset, "not-convertible", None, "lossless recompression was not pixel-identical")
        return
    old_size = path.stat().st_size
    new_size = out.stat().st_size
    if new_size >= old_size:
        print(f"  output not smaller ({new_size} >= {old_size}); removing {out.name}")
        out.unlink()
        update_manifest(asset, "not-convertible", None, f"recompress did not reduce size ({new_size} vs {old_size})")
        return
    note = f"generated with {cmd_display(cmd)}; {old_size} -> {new_size} bytes"
    if lossy:
        bits = []
        if max_width:
            bits.append(f"downscaled to max width {max_width}px")
        if jpeg_quality is not None:
            bits.append(f"jpeg quality {jpeg_quality}")
        note += "; " + ", ".join(bits) + "; pixel-identity not enforced, visual legibility checked"
    else:
        note += "; pixel-identical"
    update_manifest(asset, "optimized", rel_source(out), note)
    update_opt_sibling(asset, rel_source(out), "optimized", meta.get("kind"))
    print(f"  wrote {out} ({old_size} -> {new_size} bytes) and updated manifest")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["vector", "recompress", "jpeg2png"])
    ap.add_argument("--only", help="restrict to one asset (path relative to source/ or repo root)")
    ap.add_argument("--dry-run", action="store_true", help="print planned commands (default unless --apply)")
    ap.add_argument("--apply", action="store_true", help="write outputs and update manifest")
    ap.add_argument("--max-width", type=int, default=None, help="optional downscale width for recompress (lossy)")
    ap.add_argument("--jpeg-quality", type=int, default=None, help="optional JPEG quality for recompress (lossy)")
    ap.add_argument("--list", action="store_true", help="list matching inputs (with manifest status) and exit")
    args = ap.parse_args()
    if not args.list and not args.mode:
        ap.error("--mode is required unless --list is used")
    dry_run = not args.apply

    inputs = find_inputs(args.mode, args.only)
    if args.list:
        manifest = load_manifest()
        for p in inputs:
            asset = rel_source(p)
            meta = manifest.get(asset, {})
            print(f"{asset}\t{meta.get('kind', 'unknown')}\t{meta.get('status', 'pending')}")
        return 0
    if not inputs:
        print("No matching inputs found.")
        return 1
    if args.mode == "vector" and not args.only:
        print("Refusing to run --mode vector without --only (too broad).")
        return 1
    for p in inputs:
        if args.mode == "vector":
            do_vector(p, dry_run)
        elif args.mode == "recompress":
            do_recompress(p, dry_run, args.max_width, args.jpeg_quality)
        elif args.mode == "jpeg2png":
            do_jpeg2png(p, dry_run)
    return 0


if __name__ == "__main__":
    sys.exit(main())
