# Temporary image review tooling

Temporary infrastructure used to track the conversion of documentation bitmaps
to SVG / code blocks / optimised PNGs. It is meant to be removed at final cleanup.
Old bitmaps, review markers, `image_review.rst` and this tooling are intentionally
left in place for user approval; no commit/push or final cleanup is done here.
Old images are never deleted during review: previously removed originals were
restored and are listed in the review page (finalized parallel/Shortstep PNGs
stacked above their SVGs; unreferenced restored assets marked `dead`).

**Exclusion:** `model/figures/test_cases/`, `model/figures/mld_from_various_criteria.png`,
`model/figures/obstruction_flexibility.png`, `model/figures/obstruction_intro.png`,
`_static/logo_CROCO.png`, `_static/logo_CROCO_2.png`,
`model/figures/cpl_in_ww3.png`, `model/figures/cpl_scheme_pour_doc.png`,
`model/figures/schema_MLD_BLT.png`, `model/figures/grid/vcoord_ex4.png`,
`model/figures/grid/vcoord_ex4_opt.png`, `model/figures/grid/vcoord_ex6.png`,
`model/figures/grid/vcoord_ex6_opt.png`, `model/figures/linearADV.png`,
`model/figures/linearADV_Co4.png`, `model/figures/mustang/fig_bioturb_Db1.jpg`,
and `model/figures/mustang/fig_bioturb_Db1_opt.jpg` are excluded from the image
review/conversion workflow. They are left untouched, removed from the review
page/manifest, and skipped by `gen_image_review.py`, `convert_assets.py`,
`triage_images.py`, and `verify_images.py`.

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
  via `:download:`. The "Converted to SVG" table uses a smaller CSS font size.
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
  hand-authored schematic/logo SVGs (MLD, Shortstep, filters, river, weno5z,
  nesting, grid_adv, Metropolis_3, parallel grids, flocmod figures).
- `svg_src/generate_diagram_svgs.py` — hand-authored SUBMASSBALANCE grids and
  timestepping schematics (base + 4 annotated variants).
- `svg_src/generate_parallel_svgs.py` — generator for the parallel diagrams
  (and one-time vectorization of the two MPI_NOLAND maps while their original
  PNGs are still present).
- `svg_src/generate_figure_svgs.py` — vectorized top-level figures
  (`stogen_diag`).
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
  LaTeX build, which rasterizes SVG via `sphinx.ext.imgconverter`/ImageMagick.
- Shapes use **solid fills only** (rectangles/polygons/paths, filled rings and
  ribbons for lines/curves). ImageMagick's built-in SVG renderer (used when
  `rsvg-convert` is unavailable, as in CI) does not render SVG `stroke`
  attributes reliably and ignores `<pattern>` fills, so fill-only SVG is
  required for predictable PDF output.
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

Generator/manifest source of truth: **60 bitmap assets** in the manifest
(58 listed in the review page; 2 `*_opt` artifacts), **52 page references**,
**35 stacked refs**. Manifest status counts: `converted: 34`,
`optimized: 4` (2 originals + 2 `_opt` artifacts), `not-convertible: 19`,
`dead: 3`. The review page is split into three sections: "Converted to SVG",
"Compressed images (optimized)", and "Not converted".

Unreferenced figures (no reference in any `.rst` or `conf.py`) were removed:
`_static/logo_CROCO.png`, `model/figures/MLD_density.*`,
`model/figures/MLD_temperature.*`, `model/figures/cpl_scheme_pour_doc.pdf`,
the six unreferenced `parallel/` diagrams, `test_cases/test_cases_sandbar_u.png`,
`tutos/figures/cpl_workflow.png_old`, and the eight unreferenced
`tutos/old/datarmor/FIG/FORMATION/` images.

- **Parallel images and Shortstep converted to SVG**: all images in
  `model/figures/parallel/` have SVG replacements and `Shortstep.png` has
  `Shortstep.svg`; old PNGs were restored for review and are stacked above the
  SVGs/code blocks in `model.parallel.rst` and
  `model.numerics.timestepping.rst` with `IMAGE-REVIEW-*` markers. The parallel
  code screenshots are replaced by native `fortran` code blocks.
- **Schematics / diagrams (15 SVG conversions + optimized fallback)**:
  14 clean fill-only SVGs generated by `tools/svg_src/generate_schematics.py`
  (`parallel_mpi`, `parallel_mpi_example1/2`, `parallel_openmp_example1/2`,
  `parallel_openmp`, `grid_adv`, `Shortstep`, `river_riverposition`,
  `foil/Metropolis_3`, `weno5z`, `river_dsrc_qbardir`, `river_reducsection`,
  `nesting_timestepping`). `cpl_scheme_pour_doc.png` is excluded/untouched.
  `cpl_workflow.png` is visually a different workflow diagram and stays stacked
  as `cpl_workflow_opt.png`.
- **Top-level figures and substance diagrams vectorized**:
  `filters` (hand-drawn bar plot), `stogen_diag`, the five `timestepping*`
  variants (hand-drawn schematics), both `substance/*` figures (hand-drawn
  grids), `MLD_density`, `MLD_temperature`, and `mustang/flocmod/Figure_01`,
  `Figure_02` now have fill-only SVG replacements. `obstruction_flexibility.png`,
  `obstruction_intro.png`, `schema_MLD_BLT.png`, `linearADV*.png` remain
  excluded/untouched.
- **Remaining complex schematics** (MUSTANG diagrams, FOIL, etc.) were
  losslessly recompressed where smaller.
- **Branding / site assets (`_static`)**:
  `logo_CROCO_2.png` and `logo_CROCO.png` are excluded and never shown in the
  review page; `conf.py html_logo` wiring stays on the original PNG.
  `croco_index.jpg` is losslessly optimized to
  `croco_index_opt.jpg`; `index.rst` keeps `|foo|` on the original and adds a
  temporary `|foo-opt|` review reference. `favicon_CROCO.png` and
  `bandeau_tutelles.png` have pixel-identical optimized `_opt` copies, but
  `conf.py html_favicon` / `latex_logo` wiring deliberately remains on the
  original PNGs (browser/LaTeX reliability; multi-institution logo strip has no
  clean vector reconstruction).
- **Plots (matplotlib-style, outside the excluded `test_cases/` directory)**:
  no generating scripts/data exist in the repository, so plots were not
  silently reconstructed. Lossless `magick -strip` recompression succeeded and
  was stacked as `*_opt.png` for the large majority (pixel-identical, smaller).
  JPEGs were optimized via `convert_assets.py` (pixel-identical strip/optimize
  where smaller); `jpeg2png` remains `not-convertible` for the two advection
  JPEGs because the PNG is pixel-identical but larger.
- **Remaining rasters/maps/photos**: large PNG/JPEG rasters were losslessly
  optimized with `*_opt.*` siblings.
- **Not-convertible (4 assets, original kept and referenced)**:
  - `model/figures/mustang/diffusion_sed11.jpg` — lossless and quality-85 both larger.
  - `tutos/figures/tuto_littoral_bathy.png` — lossless recompress larger.
  - `tutos/figures/Non_monotonic_advection_schemes.jpeg` — jpeg2png pixel-identical but larger.
  - `tutos/figures/monotonic_or_quasi_monotonic_advection_schemes.jpeg` — jpeg2png pixel-identical but larger.

## WebP / AVIF decision

WebP/AVIF are intentionally **not** adopted for replacements. The LaTeX builder
rasterizes/converts SVG and image formats through ImageMagick, and CI codec
support is not guaranteed; the review workflow requires predictable Sphinx HTML
and PDF handling across the local and CI toolchains.

## CI SVG finding

CI builds from the `croco_docker_REPOS/sphinx_pdf` image (which installs its own
requirements, not `DOCUMENTATION/requirements.txt`) and has `imagemagick` but no
`inkscape`/`rsvg-convert`/`cairosvg`. `sphinx.ext.imgconverter` is enabled in
`conf.py`; a local probe showed Sphinx converts SVG to a raster image through
ImageMagick for the LaTeX builder, and the HTML build embeds the SVG natively.
`image_conversion_dpi = 150` controls only that raster fallback. All new SVGs
are fill-only and were checked with `check_svg.py --render` so they rasterize
correctly with ImageMagick's internal SVG renderer. If the CI ImageMagick policy
blocks conversion, the documented fallback is `sphinxcontrib-svg2pdfconverter`
+ `cairosvg` in `DOCUMENTATION/requirements.txt` and
`pip install sphinxcontrib-svg2pdfconverter cairosvg` in the `.docs` job of
`.gitlab-ci.yml`, switching the extension name in `conf.py`.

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
   `image_review_status.json`, `README.md`.
4. Remove old bitmaps that have an accepted replacement (and any JPEG originals
   superseded by a PNG).
5. Re-run `make -C DOCUMENTATION html` and `make -C DOCUMENTATION latexpdf` and
   check for broken image references.
