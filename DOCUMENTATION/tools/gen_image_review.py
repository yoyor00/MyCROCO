#!/usr/bin/env python3
"""Generate DOCUMENTATION/source/image_review.rst (temporary image review page).

Stdlib only, Python 3.8+. Runnable from the repository root or DOCUMENTATION/.
"""
import argparse
import difflib
import json
import os
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
DOC_DIR = TOOLS_DIR.parent
SOURCE_DIR = DOC_DIR / "source"
MANIFEST = TOOLS_DIR / "image_review_status.json"
OUTPUT = SOURCE_DIR / "image_review.rst"

BITMAP_EXTS = {".png", ".jpg", ".jpeg", ".gif", ".bmp", ".tif", ".tiff"}
SKIP_PARTS = {("_build",)}
# Directories/assets excluded from the image review/conversion workflow.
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

DIRECTIVE_RE = re.compile(
    r"^(?P<indent>\s*)\.\.\s+(?:\|(?P<subst>[^|]+)\|\s+)?(?P<kind>image|figure)::\s+(?P<target>\S+)\s*$"
)
CONF_ASSET_RE = re.compile(r"^\s*(html_logo|html_favicon|latex_logo)\s*=\s*['\"]([^'\"]+)['\"]", re.M)


def rel_posix(path, base):
    return Path(os.path.relpath(str(path), str(base))).as_posix()


def excluded_rel(rel):
    rel = str(rel).replace("\\", "/")
    return rel in EXCLUDE_ASSETS or any(rel.startswith(pref) for pref in EXCLUDE_PREFIXES)


def skipped(path):
    try:
        rel = rel_posix(path, SOURCE_DIR)
    except ValueError:
        rel = str(path)
    if excluded_rel(rel):
        return True
    parts = Path(path).parts
    for i in range(len(parts) - 1):
        if (parts[i], parts[i + 1]) in SKIP_PARTS:
            return True
    return "_build" in parts


def collect_bitmaps():
    assets = {}
    for p in SOURCE_DIR.rglob("*"):
        if not p.is_file():
            continue
        if p.suffix.lower() not in BITMAP_EXTS:
            continue
        if skipped(p):
            continue
        assets[rel_posix(p, SOURCE_DIR)] = p
    return assets


CODE_BLOCK_RE = re.compile(r"^(?P<indent>\s*)\.\.\s+code-block::\s*(?P<lang>\S+)\s*$")


def extract_code_block(lines, start):
    """Extract the code-block following the review marker at/after `start`."""
    cb_idx = None
    lang = "text"
    for i in range(start, min(len(lines), start + 30)):
        m = CODE_BLOCK_RE.match(lines[i])
        if m:
            cb_idx = i
            lang = m.group("lang")
            break
    if cb_idx is None:
        return None
    body = []
    content_indent = None
    for line in lines[cb_idx + 1 :]:
        if not line.strip():
            if body:
                body.append("")
            continue
        indent = len(line) - len(line.lstrip(" "))
        if content_indent is None:
            if indent == 0:
                break
            content_indent = indent
        if indent < content_indent:
            break
        body.append(line[content_indent:])
    while body and not body[-1].strip():
        body.pop()
    return {"line": cb_idx + 1, "lang": lang, "text": "\n".join(body)}


def parse_rst_refs(assets):
    refs = defaultdict(list)  # asset -> list of dicts
    unresolved = []
    for rst in sorted(SOURCE_DIR.rglob("*.rst")):
        if rst.name == "image_review.rst":
            continue
        if skipped(rst):
            continue
        if rel_posix(rst, SOURCE_DIR).startswith("tutos/old/"):
            continue
        try:
            lines = rst.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        rst_rel = rel_posix(rst, SOURCE_DIR)
        for idx, line in enumerate(lines):
            m = DIRECTIVE_RE.match(line)
            if not m:
                continue
            # Skip directives added as temporary review replacements directly
            # after an IMAGE-REVIEW marker (they are new representations, not
            # original page references).
            if any("IMAGE-REVIEW-" in l for l in lines[max(0, idx - 4) : idx]):
                continue
            target = m.group("target")
            # strip quotes if any
            if len(target) >= 2 and target[0] == target[-1] and target[0] in "'\"":
                target = target[1:-1]
            resolved = (rst.parent / target).resolve()
            try:
                asset_rel = rel_posix(resolved, SOURCE_DIR.resolve())
            except ValueError:
                asset_rel = target
            if excluded_rel(asset_rel):
                continue
            exists = resolved.is_file()
            if not exists:
                unresolved.append((rst_rel, idx + 1, target))
            stacked = False
            replacement = None
            dir_indent = len(m.group("indent").expandtabs(8))
            # Look within 30 lines after the directive, stopping at the next
            # structural element (directive/comment/heading) that is not the marker.
            code_block = None
            window = lines[idx + 1 : idx + 31]
            for wi, wline in enumerate(window):
                stripped = wline.strip()
                if not stripped:
                    continue
                indent = len(wline) - len(wline.lstrip(" \t"))
                if indent > dir_indent:
                    continue
                is_marker_start = "IMAGE-REVIEW-" in wline
                if stripped == "..":
                    # RST comment block; marker text is on the following indented line
                    look = window[wi + 1 : wi + 3]
                    if any("IMAGE-REVIEW-" in l for l in look):
                        is_marker_start = True
                if is_marker_start:
                    follow = window[wi : wi + 12]
                    text = "\n".join(follow)
                    if "code-block::" in text:
                        stacked = True
                        replacement = "code-block"
                        code_block = extract_code_block(lines, idx + 1 + wi)
                    else:
                        for fl in follow:
                            dm = DIRECTIVE_RE.match(fl)
                            if dm:
                                rtarget = dm.group("target")
                                rres = (rst.parent / rtarget).resolve()
                                try:
                                    replacement = rel_posix(rres, SOURCE_DIR.resolve())
                                except ValueError:
                                    replacement = rtarget
                                stacked = True
                                break
                    break
                # heading underline or new directive/comment ends the block
                if re.match(r"^[=\-~^*#+`]{3,}\s*$", stripped) or stripped.startswith(".. "):
                    break
                # otherwise a plain paragraph continuation (caption/body text)
            refs[asset_rel].append(
                {
                    "rst": rst_rel,
                    "doc": rst_rel[:-4] if rst_rel.endswith(".rst") else rst_rel,
                    "line": idx + 1,
                    "indent": len(m.group("indent").expandtabs(8)),
                    "subst": bool(m.group("subst")),
                    "stacked": stacked,
                    "stacked_replacement": replacement,
                    "code_block": code_block,
                    "exists": exists,
                }
            )
    return refs, unresolved


def parse_conf_assets():
    conf = SOURCE_DIR / "conf.py"
    result = defaultdict(list)
    if not conf.is_file():
        return result
    text = conf.read_text(encoding="utf-8", errors="replace")
    for m in CONF_ASSET_RE.finditer(text):
        name, value = m.group(1), m.group(2)
        rel = rel_posix((SOURCE_DIR / value).resolve(), SOURCE_DIR.resolve())
        result[rel].append({"source": "conf.py", "name": name})
    return result


def load_manifest():
    if MANIFEST.is_file():
        with MANIFEST.open(encoding="utf-8") as f:
            return json.load(f)
    return {}


def detect_replacement(asset_rel, manifest_entry, assets):
    repl = manifest_entry.get("replacement")
    if repl:
        return repl
    p = Path(asset_rel)
    candidates = []
    # same stem .svg
    candidates.append(p.with_suffix(".svg"))
    # <stem>_opt.<same ext>
    candidates.append(p.with_name(p.stem + "_opt" + p.suffix))
    # .png for .jpeg sources
    if p.suffix.lower() in (".jpeg", ".jpg"):
        candidates.append(p.with_suffix(".png"))
    for cand in candidates:
        if cand.as_posix() in assets or (SOURCE_DIR / cand).is_file():
            return cand.as_posix()
    return None


def quote_uri(path):
    if " " in path:
        return '"' + path + '"'
    return path


def escape_cell(text):
    return str(text).replace("|", "\\|")


def file_size(path):
    p = Path(path)
    try:
        return p.stat().st_size if p.is_file() else None
    except OSError:
        return None


def fmt_size(n):
    if n is None:
        return "-"
    if n >= 1024:
        return f"{n:,} B ({n/1024:.1f} KB)"
    return f"{n:,} B"


def fmt_delta(old, new):
    if old is None or new is None:
        return "-"
    d = new - old
    if old:
        pct = d / old * 100.0
        return f"{d:+,} B ({pct:+.1f}%)"
    return f"{d:+,} B"


def fmt_format(path):
    if not path or path == "code-block":
        return "reST code-block" if path == "code-block" else "-"
    suf = Path(path).suffix.lstrip(".")
    return suf.upper() if suf else "?"


def download_link(path, label=None):
    if not path or path == "code-block":
        return path or "-"
    text = label or path
    return f":download:`{text} <{path}>`"


def fmt_ratio(old, new):
    if old is None or new is None or not new:
        return "-"
    return f"{old / new:.1f}\u00d7"


def section_stats(entries):
    old = sum(e["old_size"] or 0 for e in entries if e.get("new_size") is not None)
    new = sum(e["new_size"] or 0 for e in entries if e.get("new_size") is not None)
    return old, new


def _is_opt_artifact(asset):
    return Path(asset).stem.endswith("_opt")


def _table_rows(entries, button_links=False):
    rows = []
    for e in entries:
        docs = sorted({r["doc"] for r in e["refs"]})
        pages = ", ".join(f":doc:`{d}`" for d in docs) if docs else "-"
        if e["conf"]:
            conf_desc = ", ".join(f"conf.py ({c['name']})" for c in e["conf"])
            pages = (pages + ", " if pages != "-" else "") + conf_desc
        repl = download_link(e["replacement"], "New version" if button_links else None) if e["replacement"] and e["replacement"] != "code-block" else (e["replacement"] or "-")
        rows.append([
            download_link(e["asset"], "Old version" if button_links else None),
            e["old_format"],
            fmt_size(e["old_size"]),
            repl,
            e["new_format"],
            fmt_size(e["new_size"]),
            fmt_delta(e["old_size"], e["new_size"]),
            e["kind"],
            e["status"],
            pages,
        ])
    return rows


def _emit_table(lines, entries, css_class=None, button_links=False):
    headers = ["Old file", "Old format", "Size before", "New file", "New format",
               "Size after", "Change", "Kind", "Status", "Pages"]
    lines.append(".. list-table::")
    lines.append("   :header-rows: 1")
    if css_class:
        lines.append(f"   :class: {css_class}")
    lines.append("")
    for h in headers:
        lines.append(f"   * - {h}" if h == headers[0] else f"     - {h}")
    for row in _table_rows(entries, button_links):
        for i, cell in enumerate(row):
            prefix = "   * - " if i == 0 else "     - "
            lines.append(prefix + escape_cell(cell))
    lines.append("")


def _emit_details(lines, entries, button_links=False):
    for e in entries:
        title = e["asset"]
        lines.append(title)
        lines.append("=" * len(title))
        lines.append("")
        lines.append(f"**Kind:** {e['kind']}")
        lines.append("")
        lines.append(f"**Status:** {e['status']}")
        lines.append("")
        old_link = download_link(e["asset"], "Old version" if button_links else None)
        old_line = f"**Old file:** {old_link} — format **{e['old_format']}**, size **{fmt_size(e['old_size'])}**"
        if button_links:
            lines.append(".. container:: svg-btn-wrap")
            lines.append("")
            lines.append("   " + old_line)
        else:
            lines.append(old_line)
        lines.append("")
        if e["replacement"] == "code-block":
            new_line = f"**New file:** transcribed code block (format **reST code-block**, size **{fmt_size(e['new_size'])}**)"
        elif e["replacement"]:
            new_link = download_link(e["replacement"], "New version" if button_links else None)
            new_line = f"**New file:** {new_link} — format **{e['new_format']}**, size **{fmt_size(e['new_size'])}**"
        else:
            new_line = "**New file:** *(none)* — format **-**, size **-**"
        if button_links:
            lines.append(".. container:: svg-btn-wrap")
            lines.append("")
            lines.append("   " + new_line)
        else:
            lines.append(new_line)
        lines.append("")
        lines.append(f"**Size change:** {fmt_size(e['old_size'])} → {fmt_size(e['new_size'])} ({fmt_delta(e['old_size'], e['new_size'])})")
        lines.append("")
        lines.append(f"**Notes:** {e['notes'] if e['notes'] else '*(none)*'}")
        lines.append("")
        if e.get("tikz_source"):
            lines.append(f"**TikZ source:** `{e['tikz_source']}`")
            lines.append("")
        lines.append("**Used in:**")
        lines.append("")
        if e["refs"]:
            for r in e["refs"]:
                bits = [f":doc:`{r['doc']}` (line {r['line']}"]
                if r["subst"]:
                    bits.append(", substitution")
                if r["stacked"]:
                    if r["stacked_replacement"] == "code-block":
                        bits.append(", review code-block stacked")
                    else:
                        bits.append(", review ref stacked")
                bits.append(")")
                lines.append("- " + "".join(bits))
        else:
            lines.append("- *(no page references)*")
        for c in e["conf"]:
            lines.append(f"- conf.py `{c['name']}`")
        lines.append("")
        lines.append("**Old:**")
        lines.append("")
        lines.append(f".. image:: {quote_uri(e['asset'])}")
        lines.append("")
        if e["replacement"] == "code-block":
            code = next((r["code_block"] for r in e["refs"] if r.get("code_block")), None)
            lines.append("**New (transcribed code block):**")
            lines.append("")
            if code:
                src_ref = next((r for r in e["refs"] if r.get("code_block")), None)
                if src_ref:
                    lines.append(f"Source: :doc:`{src_ref['doc']}` (line {code['line']})")
                    lines.append("")
                lines.append(f".. code-block:: {code['lang']}")
                lines.append("")
                for cl in code["text"].splitlines():
                    lines.append(("   " + cl) if cl else "")
                lines.append("")
            else:
                lines.append("*(code block not found next to review marker)*")
                lines.append("")
        elif e["replacement"]:
            lines.append("**New:**")
            lines.append("")
            lines.append(f".. image:: {quote_uri(e['replacement'])}")
            lines.append("")
        else:
            lines.append("*(no replacement)*")
            lines.append("")


def build_body(assets, refs, conf_assets, manifest, unresolved):
    entries = []
    for asset in sorted(assets):
        if _is_opt_artifact(asset):
            continue
        meta = manifest.get(asset, {})
        kind = meta.get("kind", "unknown")
        status = meta.get("status", "pending")
        notes = meta.get("notes", "")
        tikz_source = meta.get("tikz_source", "")
        replacement = detect_replacement(asset, meta, assets)
        asset_refs = refs.get(asset, [])
        old_size = file_size(SOURCE_DIR / asset)
        old_format = fmt_format(asset)
        new_size = None
        new_format = "-"
        if replacement == "code-block":
            code = next((r["code_block"] for r in asset_refs if r.get("code_block")), None)
            if code:
                new_size = len(code["text"].encode("utf-8"))
            new_format = "reST code-block"
        elif replacement:
            new_size = file_size(SOURCE_DIR / replacement)
            new_format = fmt_format(replacement)
        entries.append(
            {
                "asset": asset,
                "kind": kind,
                "status": status,
                "notes": notes,
                "tikz_source": tikz_source,
                "replacement": replacement,
                "refs": asset_refs,
                "conf": conf_assets.get(asset, []),
                "old_format": old_format,
                "old_size": old_size,
                "new_format": new_format,
                "new_size": new_size,
            }
        )

    total = len(entries)
    status_counts = Counter(e["status"] for e in entries)
    all_refs = [r for e in entries for r in e["refs"]]
    stacked_refs = sum(1 for r in all_refs if r["stacked"])
    total_refs = len(all_refs)

    converted = [e for e in entries if e["status"] == "converted"]
    compressed = [e for e in entries if e["status"] == "optimized"]
    not_converted = [e for e in entries if e["status"] not in ("converted", "optimized")]

    lines = []
    lines.append(".. (generated file header: temporary image review page)")
    lines.append("   Generated by DOCUMENTATION/tools/gen_image_review.py on " + datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"))
    lines.append("   Temporary image conversion review page -- do not edit by hand.")
    lines.append("")
    lines.append(".. raw:: html")
    lines.append("")
    lines.append("   <style>")
    lines.append("   table.svg-table { font-size: 0.78em; }")
    lines.append("   table.svg-table td, table.svg-table th { padding: 2px 4px; }")
    lines.append("   table.svg-table td { word-break: break-word; }")
    lines.append("   table.svg-table a.reference.download,")
    lines.append("   .svg-btn-wrap a.reference.download {")
    lines.append("     display: inline-block;")
    lines.append("     padding: 2px 9px;")
    lines.append("     border: 1px solid #8a94a6;")
    lines.append("     border-radius: 3px;")
    lines.append("     background: #eef2f7;")
    lines.append("     color: #1f2d3d;")
    lines.append("     text-decoration: none;")
    lines.append("     white-space: nowrap;")
    lines.append("   }")
    lines.append("   table.svg-table a.reference.download:hover,")
    lines.append("   .svg-btn-wrap a.reference.download:hover {")
    lines.append("     background: #dce4ee;")
    lines.append("     text-decoration: none;")
    lines.append("   }")
    lines.append("   table.svg-table a.reference.download code,")
    lines.append("   .svg-btn-wrap a.reference.download code {")
    lines.append("     font-family: inherit;")
    lines.append("     font-size: 0.92em;")
    lines.append("     background: transparent;")
    lines.append("     border: none;")
    lines.append("     padding: 0;")
    lines.append("     color: inherit;")
    lines.append("   }")
    lines.append("   </style>")
    lines.append("")
    lines.append("Image conversion review")
    lines.append("=======================")
    lines.append("")
    status_summary = ", ".join(f"{k}: {v}" for k, v in sorted(status_counts.items()))
    lines.append(f"Total assets: {total}. Status counts: {status_summary}. stacked refs: {stacked_refs} / {total_refs}.")
    lines.append("")
    if unresolved:
        items = ", ".join(f"{rst}:{ln} ({t})" for rst, ln, t in unresolved)
        lines.append(f"Unresolved image targets: {items}")
        lines.append("")

    c_old, c_new = section_stats(converted)
    z_old, z_new = section_stats(compressed)
    a_old, a_new = section_stats(converted + compressed)

    def _ratio_text(old, new):
        if not old or not new:
            return "n/a"
        pct = (old - new) / old * 100.0
        return f"{fmt_size(old)} &rarr; {fmt_size(new)} &mdash; <b>{pct:.1f}% smaller</b> (ratio {old / new:.1f}&times;)"

    lines.append(".. raw:: html")
    lines.append("")
    lines.append('   <div class="compression-box" style="border:1px solid #b0b8c4;background:#f5f7fa;padding:10px 14px;margin:10px 0 18px 0;border-radius:4px;font-size:0.92em;">')
    lines.append("   <b>Compression ratio</b><br/>")
    lines.append(f"   Converted to SVG: {_ratio_text(c_old, c_new)}<br/>")
    lines.append(f"   Compressed images: {_ratio_text(z_old, z_new)}<br/>")
    lines.append(f"   Overall: {_ratio_text(a_old, a_new)}")
    lines.append("   </div>")
    lines.append("")

    sections = [
        ("Converted to SVG", converted, "svg-table"),
        ("Compressed images (optimized)", compressed, None),
        ("Not converted", not_converted, None),
    ]
    for heading, group, css_class in sections:
        lines.append(heading)
        lines.append("-" * len(heading))
        lines.append("")
        intro = f"{len(group)} image(s) in this section."
        if group and heading != "Not converted":
            o, n = section_stats(group)
            if o and n:
                pct = (o - n) / o * 100.0
                intro += f" Size: {fmt_size(o)} → {fmt_size(n)} ({pct:.1f}% smaller, ratio {o / n:.1f}×)."
        lines.append(intro)
        lines.append("")
        if group:
            button_links = heading == "Converted to SVG"
            _emit_table(lines, group, css_class, button_links)
            _emit_details(lines, group, button_links)
        else:
            lines.append("*(none)*")
            lines.append("")

    return lines


def wrap_only_html(body_lines):
    out = [":orphan:", "", ".. only:: html", ""]
    for line in body_lines:
        if line.strip():
            out.append("   " + line)
        else:
            out.append("")
    return "\n".join(out).rstrip() + "\n"


def generate_text():
    assets = collect_bitmaps()
    refs, unresolved = parse_rst_refs(assets)
    conf_assets = parse_conf_assets()
    manifest = load_manifest()
    body = build_body(assets, refs, conf_assets, manifest, unresolved)
    return wrap_only_html(body)


def strip_timestamp(text):
    return "\n".join(
        line for line in text.splitlines()
        if "Generated by DOCUMENTATION/tools/gen_image_review.py on " not in line
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="check that image_review.rst is up to date")
    args = ap.parse_args()

    new_text = generate_text()
    if args.check:
        if not OUTPUT.is_file():
            print(f"{OUTPUT} is missing; run gen_image_review.py")
            return 1
        old_text = OUTPUT.read_text(encoding="utf-8")
        if strip_timestamp(old_text) == strip_timestamp(new_text):
            print("image_review.rst is up to date")
            return 0
        diff = list(
            difflib.unified_diff(
                strip_timestamp(old_text).splitlines(),
                strip_timestamp(new_text).splitlines(),
                fromfile="image_review.rst (on disk)",
                tofile="image_review.rst (generated)",
                lineterm="",
            )
        )
        print(f"{OUTPUT} is stale. Diff summary ({len(diff)} diff lines):")
        for line in diff[:60]:
            print(line)
        if len(diff) > 60:
            print(f"... ({len(diff) - 60} more diff lines)")
        return 1

    OUTPUT.write_text(new_text, encoding="utf-8")
    print(f"Wrote {OUTPUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
