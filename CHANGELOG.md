# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

- `mpc` keeps lines starting with `!$pos` or `!$POS` unchanged (other `!$`
  directives except `!$A...` are still dropped).

### Fixed

- `jobcomp --timings` works with AGRIF and later `make` runs in `Compile/`
  (`-DCROCO_TIMINGS` in `CPPFLAGS`).

### Changed

- Build scripts are executable Python 3 scripts;
  `OCEAN/python/compile_croco_stages.py --script NAME ... -i IN -o OUT` runs stages
  from `OCEAN/python/stage_scripts/` and removes input unless `--no-clean`.
- `mpc` is now a native Python stage script in
  `OCEAN/python/stage_scripts/mpc.py`, replacing `OCEAN/mpc.F`. It supports
  both the legacy 0/1/2-argument CLI and the stage `--fixed-form -i -o` CLI,
  and is used by the `ncjoin`/`ncrename` Makefile rules.

### Deprecated

### Removed

- `OCEAN/mpc.F`, the compiled `mpc` binary and the `CROCO_MPC` build override.

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

