# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

### Fixed

- `jobcomp --timings` now works with AGRIF and survives a later `make` in
  `Compile/` (the mode follows `-DCROCO_TIMINGS` in `CPPFLAGS`).

### Changed

- Compiling CROCO needs Python 3.7 or newer (`jobcomp` checks it), run as
  `$(PYTHON)` (default `python3`). The compile stages are one call of
  `OCEAN/python/compile_stages.py --stage-script NAME ... -i IN -o OUT`;
  scripts live in `OCEAN/python/stage_scripts/` and take the same options.
  `compile_stages.py` removes its input after success unless it is also the
  output or `--no-clean` is given.

### Deprecated

### Removed

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

