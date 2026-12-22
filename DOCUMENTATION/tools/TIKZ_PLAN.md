# Plan: TikZ-based SVGs for math-heavy diagrams

Status: proposal (not yet implemented). Focus figure: `model/figures/weno5z.png`.

## Why TikZ

The hand-authored Python/SVG generators in `tools/svg_src/` work well for
geometric grids and flowcharts, but math-heavy diagrams (curves with
subscripted labels, fractions, overbars, stencil notation) are tedious to
position manually and hard to keep typographically consistent.

TikZ gives us:
- native LaTeX math typesetting (`$q_{i-3}$`, `$\widetilde{q}_{k-\frac12}$`),
- precise relative coordinates and smooth curves (`.. controls ..`, `plot[smooth]`),
- reproducible sources (one `.tex` per figure) and easy review diffs.

## Local toolchain (verified)

- `pdflatex`, `lualatex`, `standalone.cls`, `tikz.sty`, `pgfplots.sty` are
  installed in this environment.
- `pdftocairo -svg` converts the standalone PDF to an SVG that passes
  `tools/check_svg.py --render`.
- A minimal probe (`\documentclass[tikz,border=2pt]{standalone}` with an
  arrow, a Bezier curve and `$\widetilde{q}_{k-\frac12}$`) compiles and
  converts cleanly:

  ```bash
  pdflatex -interaction=nonstopmode -halt-on-error figure.tex
  pdftocairo -svg figure.pdf figure.svg
  ```

## Proposed layout

```
DOCUMENTATION/tools/tikz/
├── weno5z.tex          # one standalone TikZ source per figure
├── ...
└── build_tikz.py       # compile all .tex -> .svg beside the original PNGs
```

`build_tikz.py`:
1. Runs `pdflatex` in a temporary directory for each `.tex`.
2. Converts `figure.pdf` → `figure.svg` with `pdftocairo -svg`.
3. Writes the SVG next to the original bitmap under `DOCUMENTATION/source/`.
4. Runs `tools/check_svg.py --render` on the result.
5. Leaves the original PNG in place for the review workflow (stacked old/new
   in the RST, shown on `image_review.html`) until final cleanup.

Sphinx integration stays the same as today: `sphinx.ext.imgconverter`
rasterizes SVG for the LaTeX builder and HTML embeds the SVG natively. If the
pdftocairo SVG has `<image>`/clip-path issues under ImageMagick, use
`pdftocairo -svg` + post-process or rasterize the PDF at 150 dpi only for the
LaTeX builder via `image_conversion_dpi`.

## Pilot: `model/figures/weno5z.png` (1280×760)

Original content to reproduce in `weno5z.tex`:
- x-axis with open arrow and small ticks, crosses at the five node positions
  `x_{i-3}`, `x_{i-2}`, `x_{i-1}`, `x_i`, `x_{i+1}` (labels below).
- Nodes `q_{i-3}`, `q_{i-2}`, `q_{i-1}`, `q_i`, `q_{i+1}` (white circles)
  with dashed vertical lines down to the axis.
- Three stencil curves:
  - purple: `q_{i-3} → q_{i-2} → q_{i-1}` up to the lowest interfacial dot,
  - red: `q_{i-2} → q_{i-1} → q_i` through the middle dot,
  - gray: `q_{i-1} → q_i → q_{i+1}` through the top dot.
- Blue dashed vertical line at `x_{i-1/2}` with up/down arrows, the three gray
  evaluation dots and labels `$\widetilde{q}_{k-\frac12}$` (above) and
  `$x_{i-\frac12}$` (below).
- Math labels rendered by LaTeX in math mode (italic variables, tight
  subscripts), which is the main quality gain over the current SVG.

Sketch of the TikZ structure:

```latex
\documentclass[tikz,border=2pt]{standalone}
\usepackage{amsmath}
\begin{document}
\begin{tikzpicture}[x=0.01cm,y=-0.01cm,>=stealth]
  % coordinates in the original 1280x760 pixel frame
  \coordinate (q3) at (193,80);
  \coordinate (q2) at (397,260);
  \coordinate (q1) at (608,337);
  \coordinate (q0) at (807,154);
  \coordinate (qp) at (1009,259);
  % axes, ticks, crosses, dashed verticals ...
  \draw[thick] (12,566) -- (1180,566);
  % curves
  \draw[purple,very thick] plot[smooth] coordinates {(193,80) (397,260) (608,337) (705,300)};
  \draw[red,very thick]    plot[smooth] coordinates {(397,260) (608,337) (705,266) (807,154)};
  \draw[gray,very thick]   plot[smooth] coordinates {(608,337) (705,225) (807,154) (1009,259)};
  % labels
  \node at (150,45) {$q_{i-3}$};
  \node[blue] at (700,60) {$\widetilde{q}_{k-\frac12}$};
  ...
\end{tikzpicture}
\end{document}
```

(`y=-0.01cm` keeps the original image coordinate system so positions can be
checked directly against the PNG.)

## Rollout

1. **Pilot** — implement `tools/tikz/weno5z.tex` + `build_tikz.py`, compare the
   rendered SVG against the PNG, keep the old PNG for review.
2. **Review** — check typography and geometry on `image_review.html`.
3. **Other math-heavy candidates** (in order of benefit):
   - `grid_adv` (Arakawa-C stencil, math subscripts),
   - `Shortstep` (timeline with `$m=0$`, `$n$`, `$M^*$`),
   - `river_riverposition`, `river_dsrc_qbardir`, `river_reducsection`,
   - `MLD_density`, `MLD_temperature` (axis labels and inequalities),
   - `substance/submassbalance_*` (grids with subscripts),
   - `filters` via `pgfplots` (bar plot),
   - `mustang/flocmod/Figure_02` (fractal formulas).
4. **CI check** — confirm the `sphinx_pdf` Docker image has `standalone`/`tikz`
   (or add `texlive-pictures`/`texlive-pgf` to the image) before switching the
   default generator to TikZ.
5. **Fallback** — keep the existing Python SVG generators for non-math figures
   (flowcharts, grids) and for environments without TeX.

## Validation per figure

- `pdflatex` exit 0, `pdftocairo -svg` produces non-empty SVG.
- `python3 DOCUMENTATION/tools/check_svg.py --render <file.svg>` passes.
- `gen_image_review.py`, `verify_images.py`, Sphinx HTML + LaTeX builds pass.
- Visual side-by-side check on `image_review.html` (old PNG above, new SVG below).
