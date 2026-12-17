# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

### Fixed

- ONLINE : the first bulk file is now chosen from the model date (start or
  restart date of the run), with or without XIOS; the record counter is reset
  when the search for the first record reaches the end of a file (#658)

### Changed

### Deprecated

### Removed

- ONLINE : `yearnum`, `monthnum`, `yearend` and `monthend` have been removed from
  `&croco_online` (bulk files now follow the model date, and the run stops if
  the next file is missing). They must be deleted from existing namelists (#658)

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

