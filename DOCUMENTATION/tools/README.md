# Temporary image review tooling

Temporary infrastructure used to track the conversion of documentation bitmaps
to SVG / code blocks / optimised PNGs. It is meant to be removed at final cleanup.

## Files

- `gen_image_review.py` — scans `DOCUMENTATION/source/**/*.rst` and `conf.py`,
  collects bitmap assets and page references, and generates the temporary
  `DOCUMENTATION/source/image_review.rst` review page. `--check` exits non-zero
  when the generated page is stale (timestamps ignored).
- `convert_assets.py` — mechanical conversions, dry-run by default:
  - `--mode vector` (`.pdf`/`.eps` -> `<stem>.svg` via `pdftocairo`, fallback `gs`/`inkscape`)
  - `--mode recompress` (bitmap -> `<stem>_opt.<ext>`, pixel-lossless only unless `--max-width`)
  - `--mode jpeg2png` (`.jpeg`/`.jpg` -> `.png`, pixel-identical and only kept if smaller)
  - `--only <asset>`, `--apply` to write outputs and update the manifest.
- `image_review_status.json` — manifest keyed by source-relative asset path.
  Allowed `kind`: `code | branding | plot | schematic | raster | site-asset`.
  Allowed `status`: `pending | converted | optimized | not-convertible | dead | site-asset`.
  Unknown assets default to `kind: unknown`, `status: pending`.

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
  :scale: 50 %

..
   IMAGE-REVIEW-CODE: temporary transcription of the screenshot above

.. code-block:: fortran

   <transcribed code>
```

Insertion rules:

- Place the marker + new directive **after the complete original directive
  block** (all options and caption paragraph), at the same indentation.
- Use plain `.. image::` (not `.. figure::`) for the new image so captions and
  numbering are not duplicated; copy `:scale:`/`:width:`/`:align:` options.
- For substitutions (`|ex1|`, `|ex2|`, `|foo|`) add a parallel substitution
  name (`|ex1-svg|`) and reference it from a temporary row/paragraph with the
  same markers.
- Only add review references for assets that actually have a replacement;
  pending assets stay untouched in the pages and are listed on the review page.

## Per-batch loop

1. Pick a batch class (code screenshots / branding / plots / schematics /
   remaining raster).
2. Run `python3 DOCUMENTATION/tools/convert_assets.py --mode <mode> --dry-run`,
   review, then `--apply`. For non-mechanical assets add a hand-authored SVG or
   `code-block` and set the manifest entry to `converted` with a note.
3. Stack the new reference in the `.rst` with the `IMAGE-REVIEW-*` marker
   following the insertion rules above. Hot spots: `model/model.modules.sediment_mustang.rst`
   (17 refs), `model/model.test_cases.sediment.rst` (29 refs),
   `model/model.numerics.timestepping.rst` (7), `model/model.numerics.advec.rst`
   (4), `model/model.grid.rst` substitutions, `model/model.river.rst:168` indented.
4. Run `python3 DOCUMENTATION/tools/gen_image_review.py` and confirm the
   `stacked refs` counter increased.
5. Update `image_review_status.json` (`status`, `replacement`, `notes`) and
   commit per batch.

## CI SVG finding

CI builds from the `croco_docker_REPOS/sphinx_pdf` image (which installs its own
requirements, not `DOCUMENTATION/requirements.txt`) and has `imagemagick` but no
`inkscape`/`rsvg-convert`/`cairosvg`. `sphinx.ext.imgconverter` is enabled in
`conf.py`; a local probe with `svg_pdf_test.svg` showed Sphinx converts SVG to a
raster image through ImageMagick for the LaTeX builder without policy errors,
and the HTML build embeds the SVG natively. `image_conversion_dpi = 150` controls
only that raster fallback. If the CI ImageMagick policy blocks conversion, the
documented fallback is `sphinxcontrib-svg2pdfconverter` + `cairosvg` in
`DOCUMENTATION/requirements.txt` and `pip install sphinxcontrib-svg2pdfconverter cairosvg`
in the `.docs` job of `.gitlab-ci.yml`, switching the extension name in `conf.py`.

Note: a branch push alone does not trigger a GitLab pipeline with the current
`workflow:rules` (only default branch / MR / web / api / schedule); CI logs for
this branch require opening an MR or running a web pipeline.

## Known batch outcomes

- Code screenshots: `pending` — transcription needs visual reading (first one,
  `parallel_mpi_routine.png`, transcribed in the first batch).
- Branding (`_static/logo_CROCO_2.png`, `favicon_CROCO.png`,
  `bandeau_tutelles.png`, `croco_index.jpg`): `site-asset` — keep current
  `conf.py` wiring; favicon and `latex_logo` must stay PNG unless a vector
  source is supplied.
- Plots: `not-convertible` for now — no generating scripts (`savefig`) exist in
  the repo; requires original simulation output/scripts.
- Schematics: `pending` except `model/figures/cpl_scheme_pour_doc.pdf`
  (converted to SVG; verify visually before swapping for `cpl_workflow.png`;
  note that LaTeX rasterizes SVG at 150 dpi, which will cap detail in PDF);
  no vector sources for the rest.
- JPEG advection figures: `jpeg2png` was pixel-identical but produced larger
  PNGs, so marked `not-convertible` and the JPEGs are kept.

## Deferred final-cleanup checklist (do not run yet)

1. `grep -rn "IMAGE-REVIEW-" DOCUMENTATION/source` and remove every temporary
   marker plus the old directive/image it pairs with.
2. Delete `DOCUMENTATION/source/image_review.rst` and the `IMAGE-REVIEW-BEGIN/END`
   block in `DOCUMENTATION/source/index.rst`.
3. Delete `DOCUMENTATION/tools/gen_image_review.py`,
   `convert_assets.py`, `image_review_status.json`, `README.md`.
4. Remove old bitmaps that have an accepted replacement (including
   `model/figures/cpl_scheme_pour_doc.pdf` once its SVG is accepted, and any
   JPEG originals superseded by a PNG).
5. Re-run `make -C DOCUMENTATION html` and `make -C DOCUMENTATION latexpdf` and
   check for broken image references.
