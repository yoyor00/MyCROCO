#!/usr/bin/env python3
"""Inventory and triage of documentation bitmap assets.

Prints TSV rows: path, dimensions, mode, bytes, kind, status, refs, stacked.
Options: --pending (only pending/unknown), --unstacked (only assets with a
replacement whose references are not all stacked), --markdown.
"""
import argparse
import sys
from pathlib import Path

from PIL import Image

import gen_image_review as gir


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pending", action="store_true", help="only pending or unknown assets")
    ap.add_argument("--unstacked", action="store_true", help="only assets with unstacked refs")
    ap.add_argument("--markdown", action="store_true", help="emit Markdown table instead of TSV")
    args = ap.parse_args()

    assets = gir.collect_bitmaps()
    refs, _unresolved = gir.parse_rst_refs(assets)
    manifest = gir.load_manifest()

    rows = []
    for asset in sorted(assets):
        meta = manifest.get(asset, {})
        kind = meta.get("kind", "unknown")
        status = meta.get("status", "pending")
        asset_refs = refs.get(asset, [])
        stacked = sum(1 for r in asset_refs if r["stacked"])
        if args.pending and not (status == "pending" or kind == "unknown"):
            continue
        if args.unstacked and not (
            status == "not-convertible"
            or (meta.get("replacement") and stacked < len(asset_refs))
        ):
            continue
        path = assets[asset]
        try:
            with Image.open(path) as im:
                dims = f"{im.width}x{im.height}"
                mode = im.mode
        except OSError:
            dims, mode = "?", "?"
        rows.append(
            [
                asset,
                dims,
                mode,
                str(path.stat().st_size),
                kind,
                status,
                str(len(asset_refs)),
                str(stacked),
            ]
        )

    headers = ["asset", "dimensions", "mode", "bytes", "kind", "status", "refs", "stacked"]
    if args.markdown:
        print("| " + " | ".join(headers) + " |")
        print("|" + "|".join("---" for _ in headers) + "|")
        for row in rows:
            print("| " + " | ".join(row) + " |")
    else:
        print("\t".join(headers))
        for row in rows:
            print("\t".join(row))
    print(f"# {len(rows)} asset(s)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
