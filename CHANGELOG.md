# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

### Fixed

- `jobcomp --timings`: a later `make` in `Compile/` keeps converting the
  timing annotations (the mode now follows `-DCROCO_TIMINGS` in `CPPFLAGS`),
  and `--timings` with AGRIF stops with an error instead of building without
  timings.

### Changed

- Compiling CROCO needs Python 3.7 or newer (`jobcomp` checks it), run as
  `$(PYTHON)` (default `python3`). The Python compile stages are now one call
  of `OCEAN/python/compile_stages.py --stage-script NAME ... -i IN -o OUT`;
  the stage scripts are in `OCEAN/python/stage_scripts/` and take the same
  `[--fixed-form] -i IN -o OUT` options.

### Deprecated

### Removed

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

