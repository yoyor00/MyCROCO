#!/usr/bin/env python3
"""Strict verification of image review manifest and stacked references.

Exits non-zero if:
- any bitmap asset (including *_opt.* siblings) lacks a manifest entry,
- any asset is pending or has kind unknown,
- any asset with a replacement has any page reference that is not stacked,
- a stacked replacement target is missing on disk,
- a converted/optimized asset has neither a replacement nor a code-block
  (generated *_opt.* / converted sibling artifacts are exempt),
- any page reference points to a missing file.
"""
import sys
from pathlib import Path

import gen_image_review as gir

VALID_KINDS = {"code", "branding", "plot", "schematic", "raster", "site-asset"}
VALID_STATUSES = {"converted", "optimized", "not-convertible", "site-asset", "dead"}


def is_generated_artifact(asset):
    p = Path(asset)
    return p.stem.endswith("_opt") or (p.suffix.lower() == ".png" and p.with_suffix(".jpg").as_posix() in MANIFEST_ASSETS)


MANIFEST_ASSETS = set()


def main():
    assets = gir.collect_bitmaps()
    MANIFEST_ASSETS.update(assets)
    refs, unresolved = gir.parse_rst_refs(assets)
    manifest = gir.load_manifest()
    errors = []

    for rst, line, target in unresolved:
        errors.append(f"unresolved image target {target} in {rst}:{line}")

    for asset in sorted(assets):
        meta = manifest.get(asset)
        if meta is None:
            errors.append(f"missing manifest entry: {asset}")
            continue
        kind = meta.get("kind", "unknown")
        status = meta.get("status", "pending")
        replacement = meta.get("replacement")
        asset_refs = refs.get(asset, [])
        if kind not in VALID_KINDS:
            errors.append(f"invalid/unknown kind for {asset}: {kind}")
        if status == "pending" or status not in VALID_STATUSES:
            errors.append(f"invalid/pending status for {asset}: {status}")
        if status in ("converted", "optimized") and not replacement and not is_generated_artifact(asset):
            errors.append(f"{status} asset has no replacement/code-block: {asset}")
        if replacement and replacement != "code-block":
            if not (gir.SOURCE_DIR / replacement).is_file():
                errors.append(f"replacement target missing for {asset}: {replacement}")
        for r in asset_refs:
            if replacement and not r["stacked"]:
                errors.append(
                    f"replacement not stacked at {r['rst']}:{r['line']} for {asset} ({replacement})"
                )
            if r["stacked"]:
                sr = r.get("stacked_replacement")
                if sr == "code-block":
                    if not r.get("code_block"):
                        errors.append(f"stacked code-block not found at {r['rst']}:{r['line']} for {asset}")
                elif sr and not (gir.SOURCE_DIR / sr).is_file():
                    errors.append(f"stacked replacement missing for {asset} at {r['rst']}:{r['line']}: {sr}")

    # Every *_opt.* file must have a manifest entry (covered above too).
    for asset in sorted(assets):
        if Path(asset).stem.endswith("_opt") and asset not in manifest:
            errors.append(f"unmanifested _opt file: {asset}")

    # Print compact table.
    print(f"{'asset':70} {'kind':11} {'status':15} {'replacement':38} {'refs':>4} {'stacked':>7}")
    for asset in sorted(assets):
        meta = manifest.get(asset, {})
        asset_refs = refs.get(asset, [])
        stacked = sum(1 for r in asset_refs if r["stacked"])
        print(
            f"{asset:70} {str(meta.get('kind', '-')):11} {str(meta.get('status', '-')):15} "
            f"{str(meta.get('replacement') or '-'):38} {len(asset_refs):>4} {stacked:>7}"
        )
    print()
    if errors:
        print(f"VERIFY FAILED: {len(errors)} issue(s)")
        for e in errors:
            print(f"  - {e}")
        return 1
    print(f"VERIFY OK: {len(assets)} bitmap assets checked, {sum(len(v) for v in refs.values())} page refs all consistent")
    return 0


if __name__ == "__main__":
    sys.exit(main())
