# TikZ figures

TikZ sources for documentation schematics. Each source `tikz_figures/<relpath>.tex`
is compiled to `source/<relpath>.svg` (same folder as the original figure), so RST
pages keep referencing `figures/<name>.svg` unchanged.

The generated SVG is committed to git; Sphinx builds do **not** need TeX. Only
regenerating the figures does.

## Toolchain

- `lualatex` with `standalone`, `tikz`, `pgfplots`, `fontspec`, `unicode-math`
  and the `DejaVu Sans` / `DejaVu Math TeX Gyre` OpenType fonts (TeX Live).
- `pdftocairo` (poppler-utils).

Modern math is set in `preamble.tex` (`fontspec` + `unicode-math`,
`DejaVu Sans` + `DejaVu Math TeX Gyre`); every figure starts with
`\documentclass[tikz,border=0pt]{standalone}` and `\input{preamble.tex}`.

## Writing a figure

- Put the source at `tikz_figures/<relpath>.tex`, mirroring the original image
  path under `source/` (e.g. `source/model/figures/filters.svg` ->
  `tikz_figures/model/figures/filters.tex`).
- Declare the nominal output size in a header comment: `% svg-size: 1280x261`
  (original bitmap pixel dimensions). This becomes the SVG `width`/`height` so
  existing RST `:scale:` / `:width:` options keep the same layout.
- Use a TikZ bounding box with the same aspect ratio as `% svg-size:` (for
  example `x=1pt,y=1pt` with `\useasboundingbox (0,0) rectangle (1280,261);`).
  Coordinates can then be read directly from the original bitmap.
- Text and math are converted to glyph outlines in the SVG (no font dependency).

## Building

```bash
# from DOCUMENTATION/
make tikz          # rebuild all source/**/*.svg from tikz_figures/*.tex
make tikz-check    # verify committed SVGs are up to date (non-zero if stale)

# or directly
python3 tikz_figures/build_tikz.py --only filters
python3 tikz_figures/build_tikz.py --check
```

`build_tikz.py` runs `lualatex` in a temporary directory with
`SOURCE_DATE_EPOCH=0`, `FORCE_SOURCE_DATE=1` and `TZ=UTC`, converts the PDF with
`pdftocairo -svg` (deterministic, no timestamps), rescales the root
`width`/`height` to `% svg-size:`, adds a fixed provenance comment, and fails if
the SVG contains a raster `<image>`. The output is byte-reproducible on the same
toolchain.

## Validation

```bash
python3 tools/check_svg.py --render source/model/figures/filters.svg
python3 tools/verify_images.py
python3 tools/gen_image_review.py --check
```

LaTeX builds embed the SVG as vector PDF through `sphinxcontrib.cairosvgconverter`
(`pdfimages -list` on the converted PDF shows no raster images).
