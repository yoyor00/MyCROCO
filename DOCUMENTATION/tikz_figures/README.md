# TikZ figures

Each `tikz_figures/<relpath>.tex` compiles to `source/<relpath>.svg`
(e.g. `tikz_figures/model/figures/filters.tex` ->
`source/model/figures/filters.svg`), so RST pages reference the SVG directly.
SVGs are committed; Sphinx builds need no TeX. Only regeneration does.

## Requirements

`lualatex` with `standalone`, `tikz`, `pgfplots`, `fontspec`, `unicode-math`
and `DejaVu Sans` / `DejaVu Math TeX Gyre`, plus `pdftocairo` (poppler-utils).
Every figure uses `\documentclass[tikz,border=0pt]{standalone}` and
`\input{preamble.tex}` (shared fonts/math setup).

## Writing a figure

- Header comment `% svg-size: WIDTHxHEIGHT` gives the original bitmap pixel
  dimensions; it becomes the SVG `width`/`height`, preserving existing RST
  `:scale:` / `:width:` layout.
- Match that aspect ratio in the TikZ bounding box, e.g. `x=1pt,y=1pt` with
  `\useasboundingbox (0,0) rectangle (WIDTH,HEIGHT);`.
- Text and math become glyph outlines (no font dependency in the SVG).

## Building and validation

```bash
# from DOCUMENTATION/
make tikz                 # rebuild all source/**/*.svg
make tikz-check           # verify committed SVGs are up to date
python3 tikz_figures/build_tikz.py --only filters   # single figure
```

`build_tikz.py` runs `lualatex` in a temp directory with
`SOURCE_DATE_EPOCH=0 FORCE_SOURCE_DATE=1 TZ=UTC`, converts with
`pdftocairo -svg` (no timestamps), rescales the root size to `% svg-size:`,
adds a fixed provenance comment, and rejects raster `<image>` embeds. Output is
byte-reproducible on the same toolchain. LaTeX builds embed SVGs as vector PDF
via `sphinxcontrib.cairosvgconverter`; `pdfimages -list` shows no rasters.
