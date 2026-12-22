# CROCO documentation

Sources of the CROCO documentation, built with [Sphinx](https://www.sphinx-doc.org/)
and published at https://croco-ocean.gitlabpages.inria.fr/croco/.

This used to live in the separate `croco_doc` repository; it was merged here
on 2026-12-09 so the documentation and the code it describes stay in sync.
The git history of the old repository was not preserved; old released
versions remain archived as PDFs on Zenodo:
https://zenodo.org/records/7400758 (all versions).

## Layout

```
tikz_figures/          TikZ sources for schematic figures (mirrors source/ paths)
source/
├── index.rst          entry point (toctree: model.rst, tutos.rst, ref.rst)
├── model.rst          toctree for the model documentation
├── model/             one .rst file per model topic (equations, numerics,
│                      modules, test cases...), plus model/figures/
├── tutos.rst          toctree for the tutorials
├── tutos/             one .rst file per tutorial, plus tutos/figures/
├── ref.rst, references.bib   bibliography (sphinxcontrib-bibtex)
├── _static/           logos, favicon, site-wide assets
└── conf.py            Sphinx configuration
```

## Building locally

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
make html      # -> build/html/index.html
make latexpdf  # -> build/latex/crocodoc.pdf (needs a LaTeX distribution)
```

PDF builds embed SVG images as vector graphics: `sphinxcontrib.cairosvgconverter`
(from `sphinxcontrib-svg2pdfconverter`, using `cairosvg`) converts SVG to vector
PDF for the LaTeX builder; nothing is rasterized. No ImageMagick or TeX is needed
for normal HTML/PDF documentation builds.

Figures drawn with TikZ live in `tikz_figures/` and are committed as SVG under
`source/`; see `tikz_figures/README.md` (requires `lualatex` + `pdftocairo` only
when regenerating them).

`make help` lists the other available builders (epub, texinfo, man pages...).
To build in the exact same environment as CI, use the
`registry.gitlab.inria.fr/croco-ocean/croco_docker/sphinx_pdf` image instead
of a local venv.

## Adding or editing a page

1. Add or edit an `.rst` file under `source/model/` (reference documentation)
   or `source/tutos/` (step-by-step tutorials).
2. List new files in the `toctree` of `source/model.rst` or `source/tutos.rst`
   so they appear in the navigation.
3. Put any figure next to the section that uses it (`model/figures/` or
   `tutos/figures/`), and reference it with `.. image:: figures/my_figure.png`.

reStructuredText reference:
[Sphinx's own primer](https://www.sphinx-doc.org/en/master/usage/restructuredtext/basics.html) ·
[quick cheat sheet](https://sphinx-tutorial.readthedocs.io/cheatsheet/).
Indentation is significant in RST — keep it consistent within a block.

## How it gets published

CI builds and deploys this directory via the `doc_makehtml`, `doc_makepdf`
and `pages` jobs in the top-level `.gitlab-ci.yml`, which keeps three
versions side by side: the latest release branch (site root), `master`
(`/master/`), and a preview of whichever branch triggered the pipeline
(`/dev/`). See that file for the exact logic.
