# TikZ figures (implemented workflow)

Status: implemented; the authoritative documentation is
`DOCUMENTATION/tikz_figures/README.md`. This note records the design decisions
and the remaining rollout.

## Layout

- TikZ sources: `DOCUMENTATION/tikz_figures/<relpath>.tex`, mirroring the
  original image path under `source/` (e.g.
  `source/model/figures/filters.svg` <->
  `tikz_figures/model/figures/filters.tex`).
- Generated SVG: `DOCUMENTATION/source/<relpath>.svg`, stored next to the
  original bitmap, so RST references (`.. image:: figures/<name>.svg`) and the
  review tooling stay unchanged.
- Builder: `tikz_figures/build_tikz.py` (`make tikz`, `make tikz-check`).
  Requires `lualatex` (TeX Live with tikz/pgfplots/unicode-math) and
  `pdftocairo` (poppler-utils); Sphinx builds do not need TeX.

## Reproducibility and typography

- `lualatex` with `SOURCE_DATE_EPOCH=0`, `FORCE_SOURCE_DATE=1`, `TZ=UTC`.
- Modern OpenType math via `fontspec` + `unicode-math` (`DejaVu Sans` /
  `DejaVu Math TeX Gyre`), shared `tikz_figures/preamble.tex`.
- `pdftocairo -svg` output is deterministic (no timestamps); a fixed provenance
  comment is added; raster `<image>` elements are rejected.
- Each source declares `% svg-size: WxH`; the SVG root width/height are set to
  that nominal pixel size so existing RST `:scale:`/`:width:` options keep the
  same layout.

## PDF output

`source/conf.py` uses `sphinxcontrib.cairosvgconverter` (with `cairosvg`): HTML
embeds SVG natively, and the LaTeX builder embeds vector PDF (no rasterization).
CI's `sphinx_pdf` image must install `sphinxcontrib-svg2pdfconverter`,
`cairosvg` and the system cairo library.

## Rollout

- Done: `filters` (pgfplots, two panels), `Shortstep` (timeline + brace),
  `grid_adv` (Arakawa-C grid, math labels), `weno5z` (WENO5-Z stencil),
  `nesting_timestepping`, `river_riverposition`, `mustang/flocmod/Figure_01`
  and `Figure_02`, and the
  `parallel/` diagrams (`parallel_local_global`, `parallel_mpi_decomp`,
  `parallel_mpi_exchange1`, `parallel_mpi_index`).
- Next math-heavy candidates: `river_*`, `substance/submassbalance_*`.
- Keep the Python SVG generators in `tools/svg_src/` for non-math figures
  (flowcharts, parallel diagrams).
