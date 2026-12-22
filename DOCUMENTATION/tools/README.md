# Temporary image review tooling

Temporary infrastructure used to track the conversion of documentation bitmaps
to SVG / code blocks / optimised PNGs. It is meant to be removed at final cleanup.
Old bitmaps, review markers, `image_review.rst` and this tooling are intentionally
left in place for user approval; no commit/push or final cleanup is done here.
Old images are never deleted during review: previously removed originals were
restored and are listed in the review page (finalized parallel/Shortstep PNGs
stacked above their SVGs; unreferenced restored assets marked `dead`).

**Exclusion:** the following assets are excluded from the image review/conversion
workflow (left untouched, removed from the review page/manifest, skipped by
`gen_image_review.py`, `convert_assets.py`, `triage_images.py`, and
`verify_images.py`):

- `model/figures/test_cases/`
- `model/figures/mld_from_various_criteria.png`
- `model/figures/obstruction_flexibility.png`, `model/figures/obstruction_intro.png`
- `_static/logo_CROCO.png`, `_static/logo_CROCO_2.png`, `_static/bandeau_tutelles.png`
- `model/figures/cpl_in_ww3.png`, `model/figures/cpl_scheme_pour_doc.png`
- `model/figures/schema_MLD_BLT.png`, `model/figures/stogen_diag.png`
- `model/figures/linearADV.png`, `model/figures/linearADV_Co4.png`
- `model/figures/grid/vcoord_ex4*.png`, `model/figures/grid/vcoord_ex6*.png`
- `model/figures/timestepping*.png` (all five variants)
- `model/figures/parallel/parallel_mpi_noland_atlantic.png`,
  `model/figures/parallel/parallel_mpi_noland_benguela.png`
- `model/figures/mustang/fig_bioturb_Db1.jpg`, `fig_bioturb_Db1_opt.jpg`

**10% compression rule:** a compressed `*_opt.*` copy is only kept if it is at
least 10% smaller than the original. Otherwise the `_opt` file and its review
markup are removed and the original is listed under "Not converted".

## Files

- `gen_image_review.py` — scans `DOCUMENTATION/source/**/*.rst` and `conf.py`,
  collects bitmap assets (including `*_opt.*` siblings) and page references, and
  generates the temporary `DOCUMENTATION/source/image_review.rst` review page.
  The page is split into "Converted to SVG", "Compressed images (optimized)" and
  "Not converted" sections, shows a compression-ratio box, old/new file names,
  formats and sizes before/after, and links old/new files directly to the files
  via `:download:`. The "Converted to SVG" table uses a smaller CSS font size;
  in that section the download links are shown as "Old version" / "New version"
  buttons instead of file paths.
  Supports `replacement: "code-block"` by extracting the transcribed code block
  after the `IMAGE-REVIEW-CODE` marker. `--check` exits non-zero when the
  generated page is stale (timestamps ignored).
- `verify_images.py` — strict manifest/reference verification: no pending/unknown
  assets, every bitmap (including `*_opt.*`) has a manifest entry, every
  replacement target exists, every page reference for an asset with a
  replacement is stacked, and stacked code blocks are present. Prints a compact
  per-asset table (asset, kind, status, replacement, refs, stacked).
- `convert_assets.py` — mechanical conversions, dry-run by default:
  - `--mode vector` (`.pdf`/`.eps` -> `<stem>.svg`; requires `--only`)
  - `--mode recompress` (bitmap -> `<stem>_opt.<ext>`; pixel-lossless unless
    `--max-width` or `--jpeg-quality` is supplied, in which case pixel-identity
    is not enforced and visual legibility must be checked)
  - `--mode jpeg2png` (`.jpeg`/`.jpg` -> `.png`, pixel-identical and only kept if smaller)
  - `--only <asset>`, `--apply`, `--list` (list matching inputs with manifest
    kind/status; without `--mode` it scans all modes), `--max-width`,
    `--jpeg-quality`.
  - Excludes `*_opt.*` inputs to prevent recursion, auto-adds manifest entries
    for generated `_opt` siblings, and skips recompress on assets already
    converted to SVG or marked converted.
- `triage_images.py` — inventory/triage report (`path, dimensions, mode, bytes,
  kind, status, refs, stacked`); `--pending`, `--unstacked`, `--markdown`.
- `check_svg.py` — validates every new SVG: XML parse, `viewBox` or
  width/height, no `<image>` raster embeds, no scripts/external URLs, reports
  text/fonts/size; `--render` rasterizes with ImageMagick at 150 dpi to `/tmp`
  and checks non-empty output.
- `svg_src/generate_schematics.py` — reproducible generator for the
  hand-authored SVGs (river_dsrc_qbardir, river_reducsection, Metropolis_3,
  parallel grids, flocmod Figure_02).
- `../tikz_figures/` (permanent, outside `tools/`) — TikZ sources mirroring
  `source/` paths and `build_tikz.py` (lualatex + pdftocairo) that writes the
  SVG next to the original figure in `source/`. The following SVGs are now
  generated from `tikz_figures/model/figures/*.tex` (see
  `tikz_figures/README.md`): `filters`, `Shortstep`, `grid_adv`, `weno5z`,
  `nesting_timestepping`, `river_riverposition`, `mustang/flocmod/Figure_01`,
  `Figure_02` and the
  `parallel/` diagrams `parallel_local_global`, `parallel_mpi_decomp`,
  `parallel_mpi_exchange1`, `parallel_mpi_index`.
- `svg_src/generate_diagram_svgs.py` — hand-authored SUBMASSBALANCE grids.
- `svg_src/generate_figure_svgs.py` — reserved (all figures now hand-authored).
- `TIKZ_PLAN.md` — background notes on the TikZ migration (implemented
  workflow now lives in `../tikz_figures/README.md`).
- `image_review_status.json` — manifest keyed by source-relative asset path.
  Allowed `kind`: `code | branding | plot | schematic | raster | site-asset`.
  Allowed `status`: `pending | converted | optimized | not-convertible | dead | site-asset`.
  Unknown assets default to `kind: unknown`, `status: pending`.

## Repeatable workflow commands

```bash
# Inventory / pending / unstacked worklist
python3 DOCUMENTATION/tools/triage_images.py --pending
python3 DOCUMENTATION/tools/triage_images.py --unstacked

# Mechanical recompress for one asset (lossless first, then explicit lossy/downscale if needed)
python3 DOCUMENTATION/tools/convert_assets.py --mode recompress --only <asset> --apply
python3 DOCUMENTATION/tools/convert_assets.py --mode recompress --only <asset> --max-width 900 --apply
python3 DOCUMENTATION/tools/convert_assets.py --mode recompress --only <asset> --jpeg-quality 85 --apply
python3 DOCUMENTATION/tools/convert_assets.py --mode jpeg2png --only <asset> --apply

# Regenerate schematic/logo SVGs and validate all SVGs
python3 DOCUMENTATION/tools/svg_src/generate_schematics.py
python3 DOCUMENTATION/tools/check_svg.py --render

# Regenerate / check TikZ-generated SVGs (requires lualatex + pdftocairo)
python3 DOCUMENTATION/tikz_figures/build_tikz.py
python3 DOCUMENTATION/tikz_figures/build_tikz.py --check

# Regenerate review page, staleness check, strict verification
python3 DOCUMENTATION/tools/gen_image_review.py
python3 DOCUMENTATION/tools/gen_image_review.py --check
python3 DOCUMENTATION/tools/verify_images.py

# Local Sphinx validation
/tmp/croco_doc_venv/bin/sphinx-build -b html DOCUMENTATION/source /tmp/croco_doc_html
/tmp/croco_doc_venv/bin/sphinx-build -b latex DOCUMENTATION/source /tmp/croco_doc_latex
# optional PDF smoke test (latexmk absent): pdflatex -interaction=nonstopmode crocodoc.tex
```

## SVG quality standard

- Clean explicit `viewBox` plus width/height; transparent background.
- Generic font stack `DejaVu Sans, Helvetica, Arial, sans-serif`; text is
  verified through `check_svg.py --render` (ImageMagick 150 dpi) and through the
  LaTeX build, which embeds SVG as vector PDF via
  `sphinxcontrib.cairosvgconverter` (CairoSVG).
- Hand-authored SVGs use **solid fills only** (rectangles/polygons/paths, filled
  rings and ribbons for lines/curves), because ImageMagick's built-in SVG
  renderer does not render `stroke` attributes reliably and ignores `<pattern>`
  fills. TikZ-generated SVGs keep `stroke` attributes and are fine: they are
  rendered by browsers (HTML) and CairoSVG (vector PDF), not ImageMagick.
- No embedded raster `<image>`, external CSS/fonts/URLs, or scripts.
- Palette/stroke widths/arrows consistent with the original documentation
  diagrams; labels readable at the original `:scale:`/`:width:` display size.
- Programmatic diagrams are regenerated from `tools/svg_src/`; hand-authored
  SVGs are minimal and checked with `check_svg.py`.

## Review markup conventions (temporary)

New-format replacement stacked under an existing `image`/`figure`:

```rst
.. image:: figures/parallel/parallel_openmp.png

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_openmp.svg
   :scale: <same as original, if any>
```

Code screenshot replaced by a code block:

```rst
.. image:: figures/parallel/parallel_mpi_routine.png

..
   IMAGE-REVIEW-CODE: temporary transcription of the screenshot above

.. code-block:: fortran

   <transcribed code>
```

Insertion rules:

- Place the marker + new directive **after the complete original directive
  block** (all options and caption paragraph), at the same indentation.
- Use plain `.. image::` (not `.. figure::`) for the new image so captions and
  numbering are not duplicated; copy `:scale:`/`:width:`/`:align:`/`:height:`.
- For substitutions (`|ex1|`, `|ex2|`, `|foo|`) add a parallel substitution
  name (`|ex1-svg|`, `|foo-opt|`) and reference it from a temporary row/paragraph
  with the same markers.
- Only add review references for assets that actually have a replacement;
  `not-convertible` assets stay untouched and are listed on the review page.

## Batch outcomes (this pass)

Generator/manifest source of truth: **50 bitmap assets** in the manifest
(49 listed in the review page; 1 `*_opt` artifact), **44 page references**,
**27 stacked refs**. Manifest status counts: `converted: 26`,
`optimized: 2` (1 original + 1 `_opt` artifact), `not-convertible: 19`,
`dead: 3`. The review page is split into "Converted to SVG", "Compressed images
(optimized)" and "Not converted".

- **Parallel images and Shortstep converted to SVG**: the parallel diagrams and
  `Shortstep.png` have SVG replacements stacked above/below the original PNGs in
  the RST pages. The parallel code screenshots are replaced by native `fortran`
  code blocks. The two MPI_NOLAND maps are excluded/untouched.
- **TikZ-generated SVGs**: `filters` (bar plot, pgfplots), `Shortstep`
  (timeline with brace), `grid_adv` (Arakawa-C grid), `weno5z` (WENO5-Z
  stencil), `nesting_timestepping`, `river_riverposition`,
  `mustang/flocmod/Figure_01` and `Figure_02`, and the `parallel/` diagrams (`parallel_local_global`,
  `parallel_mpi_decomp`, `parallel_mpi_exchange1`, `parallel_mpi_index`) are
  drawn in `tikz_figures/model/figures/*.tex` (reproducible
  `tikz_figures/build_tikz.py` pipeline).
- **Hand-authored SVGs**: `river_dsrc_qbardir`, `river_reducsection`,
  `Metropolis_3`, parallel grids, `mustang/flocmod/Figure_02`, and both
  `substance/*` figures are clean fill-only SVGs drawn from scratch.
- **Excluded assets** are listed above; `timestepping*`, `stogen_diag`,
  `schema_MLD_BLT`, `linearADV*`, `cpl_in_ww3`, `cpl_scheme_pour_doc`,
  `parallel_mpi_noland_*`, the logos, `bandeau_tutelles.png`, and
  `fig_bioturb_Db1*` are not converted.
- **10% rule**: compressed `*_opt` copies below the 10% threshold were removed
  and their originals listed under "Not converted". Only
  `tutos/figures/cpl_workflow_opt.png` remains as a compressed replacement.
- **Remaining rasters/maps/photos**: kept as original PNG/JPEG; unreferenced
  figures were deleted.

## WebP / AVIF decision

WebP/AVIF are intentionally **not** adopted for replacements. The LaTeX builder
converts SVG to vector PDF through CairoSVG and other image formats through
ImageMagick, and CI codec support is not guaranteed; the review workflow
requires predictable Sphinx HTML and PDF handling across the local and CI
toolchains.

## SVG / PDF pipeline

`conf.py` uses `sphinxcontrib.cairosvgconverter` (from
`sphinxcontrib-svg2pdfconverter`, with `cairosvg`): HTML embeds SVG natively and
the LaTeX builder embeds vector PDF converted by CairoSVG — no rasterization and
no ImageMagick. Both packages are listed in `DOCUMENTATION/requirements.txt`.

CI builds from the `croco_docker_REPOS/sphinx_pdf` image, which installs its own
requirements (not `DOCUMENTATION/requirements.txt`): that image must include
`sphinxcontrib-svg2pdfconverter`, `cairosvg` and the system cairo library.
There is no raster fallback.

Note: a branch push alone does not trigger a GitLab pipeline with the current
`workflow:rules` (only default branch / MR / web / api / schedule); CI logs for
this branch require opening an MR or running a web pipeline.

## Deferred final-cleanup checklist (do not run yet)

1. `grep -rn "IMAGE-REVIEW-" DOCUMENTATION/source` and
   `grep -rn "Review image:" DOCUMENTATION/source` and remove every temporary
   marker, the old directive/image it pairs with, and the visible
   `Review image: |...|` paragraphs (`index.rst:60`, `model.grid.rst:106,117`).
2. Delete `DOCUMENTATION/source/image_review.rst` and the `IMAGE-REVIEW-BEGIN/END`
   block in `DOCUMENTATION/source/index.rst` (including the temporary `|foo-opt|`
   review row/paragraph if added).
3. Delete `DOCUMENTATION/tools/gen_image_review.py`, `convert_assets.py`,
   `triage_images.py`, `check_svg.py`, `verify_images.py`, `svg_src/`,
   `image_review_status.json`, `README.md`. Keep
   `DOCUMENTATION/tikz_figures/` (permanent TikZ sources + `build_tikz.py`).
4. Remove old bitmaps that have an accepted replacement (and any JPEG originals
   superseded by a PNG).
5. Re-run `make -C DOCUMENTATION html` and `make -C DOCUMENTATION latexpdf` and
   check for broken image references.
