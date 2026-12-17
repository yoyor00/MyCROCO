# Changelog

Release changelog are available here : https://gitlab.inria.fr/croco-ocean/croco/-/releases

## [x.x.x] - xxxx-xx-xx

### Added

- DIAGNOSTICS_DIAPYCNAL : online diagnostics of diapycnal diffusivity,
  diapycnal velocity and buoyancy budget (`K_dia`, `b_flux_dia`, `w_dia`,
  `gradb2_dia`, `b_rhs`, `b_rate`, `b_adv` and r.h.s. of passive tracers;
  budget terms are volume integrated as in DIAGNOSTICS\_TS; `gradb2_dia`
  = |grad b|^2 allows to build the gradient-weighted effective diffusivity
  <b\_flux\_dia>/<gradb2\_dia> from averages), written in
  croco\_diags\_diapycnal(\_avg).nc and controlled by the
  &croco\_diags\_diapycnal(\_avg) namelist blocks, or with XIOS
  (`_DIAPYCNAL` file group, passive tracer r.h.s. not available). Diffusive fluxes
  include lateral and vertical mixing and the diffusive part of the
  advection schemes. Can be used with or without DIAGNOSTICS\_TS (not
  compatible with DIAGNOSTICS\_TSVAR). Replaces DIAGNOSTICS\_PV and
  DIAGNOSTICS\_DISS (#635)

- ADVECTION : new cpp key BIO\_VADV\_WENO5 for WENO5 vertical advection of
  passive/biology/sediment tracers only, independently from the TS\_VADV
  scheme of the active tracers (as BIO\_HADV\_WENO5 for horizontal
  advection). Not defined by default.

- DIAGNOSTICS\_UV with BSTRESS\_FAST : new term `u_drag`, `v_drag` (also
  with XIOS): bottom drag applied in the fast mode, averaged over the fast
  steps (bottom level only). It is part of `u_fast`, `v_fast` (with
  BSTRESS\_FAST the drag is not part of `vmix`).

### Fixed

- OUTPUTS : the units attributes of several momentum diagnostics (`cor`,
  `prsgrd`, `hmix`, `hdiff`, `vmix`, `nudg`, `baro`, MRL\_WCI terms) and the
  `time_step` long\_name in averages files were written to the variables of
  the history file; `u_rate`/`v_rate` had no units.
- DIAGNOSTICS\_VRT : the vorticity terms computed from the (volume
  integrated) momentum terms were not consistent with `vrt_wind` and
  `vrt_drag`. All vorticity terms are now integrated over the cell
  surface (circulation tendency, m3 s-2), as the other budgets. With XIOS,
  the vorticity terms are now on the psi grid (as in netCDF) instead of
  the rho grid.

- DIAGNOSTICS\_KE, DIAGNOSTICS\_VRT with BSTRESS\_FAST : `ke_drag` and
  `vrt_drag` used the bottom stress of the last fast step only; they now
  use the bottom stress averaged over the fast steps, consistent with the
  drag part of the `fast` term (`ke_drag` is the drag part of `ke_fast`).

### Changed

- DIAGNOSTICS\_UV : the momentum nudging term is renamed `u_forc`/`v_forc`
  (was `u_nudg`/`v_nudg`), as the tracer forcing terms. With XIOS it is
  included in `u_vmix`/`v_vmix`.
- DIAGNOSTICS\_KE, DIAGNOSTICS\_VRT : the nudging term is renamed `ke_forc` /
  `vrt_forc` (was `ke_nudg`/`vrt_nudg`). With XIOS it is included in
  `ke_vmix`/`vrt_vmix` (`vrt_vmix` is now written; `vrt_wind` and `vrt_drag`
  are parts of it).
- DIAGNOSTICS\_BARO : the barotropic/baroclinic coupling term (`baro`) is
  now removed from the vertical mixing term (`vmix`) of the momentum, KE
  and vorticity budgets (netCDF and XIOS), so that it is a separate term
  of the budget. Before, it was included in both `vmix` and `baro`. The
  XIOS `baro` fields are only defined with DIAGNOSTICS\_BARO.

- DIAGNOSTICS_TS : for non-spline vertical tracer advection schemes, the
  diffusive part of the scheme is now counted in `<trc>_vmix` instead of
  `<trc>_vadv`, for all tracers, with or without DIAGNOSTICS_DIAPYCNAL (as
  already done for horizontal advection). `vadv + vmix` is unchanged. Also
  fixes the DIAGNOSTICS_DIAPYCNAL budgets and fluxes with MUSTANG (#635)

### Deprecated

### Removed

- DIAGNOSTICS_PV and DIAGNOSTICS_DISS cpp keys have been removed, replaced by
  DIAGNOSTICS\_DIAPYCNAL. The momentum r.h.s. (`u_rhs`, `v_rhs`) and the
  DIAGNOSTICS\_PV\_FULL outputs are no longer available. The
  &croco\_diags\_pv(\_avg) namelist blocks are renamed
  &croco\_diags\_diapycnal(\_avg) (#635)

### Contributors on this release

- Contributors already on board : 
  
- New contributors : 

