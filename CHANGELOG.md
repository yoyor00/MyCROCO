# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

### Fixed

- `jobcomp --timings` works with AGRIF and later `make` runs in `Compile/`
  (`-DCROCO_TIMINGS` in `CPPFLAGS`).

### Changed

- Build scripts use `$(PYTHON)` (default `python3`);
  `OCEAN/python/compile_croco_stages.py --script NAME ... -i IN -o OUT` runs stages
  from `OCEAN/python/stage_scripts/` and removes input unless `--no-clean`.
- `./mpc` runs as a build stage (override with `CROCO_MPC`); the
  `cat ... | ./mpc` pipelines were removed from the Makedefs rules.

### Deprecated

### Removed

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

