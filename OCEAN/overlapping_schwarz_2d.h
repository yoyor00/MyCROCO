!
#ifndef MPI_OLS_2D_MAX_ADD_LAYERS
# define MPI_OLS_2D_MAX_ADD_LAYERS 0
#endif
#if MPI_OLS_2D_MAX_ADD_LAYERS < 0
# error "MPI_OLS_2D_MAX_ADD_LAYERS must be >= 0"
#endif
#ifndef MPI
# undef MPI_OLS_2D_MAX_ADD_LAYERS
# define MPI_OLS_2D_MAX_ADD_LAYERS 0
#endif

#ifndef OVERLAPPING_SCHWARZ_2D_H
#define OVERLAPPING_SCHWARZ_2D_H
! OLS (overlapping Schwarz latency hiding) for distributed memory communication.
!
! `MPI_OLS_2D_MAX_ADD_LAYERS` is the compile-time capacity (maximum number
! of extra halo layers, 0 = no OLS capacity, zero extra memory). The runtime
! parameters `lols_2d`, `ols_2d_add_layers`, `ols_2d_comm_n_times` and
! `ols_2d_ts_halo_reduction` are read from the `&croco_ols` namelist section.
!
! The former compile-time value keys (`MPI_OLS_2D`, `MPI_OLS_2D_ADD_LAYERS`,
! `MPI_OLS_2D_COMM_N_TIMES`, `MPI_OLS_2D_TS_HALO_REDUCTION`) have been
! replaced by the capacity key above and the runtime namelist parameters.
!

#if defined(MPI_OLS_2D)
# error "MPI_OLS_2D is no longer supported: use MPI_OLS_2D_MAX_ADD_LAYERS and the &croco_ols namelist"
#endif
#if defined(MPI_OLS_2D_ADD_LAYERS)
# error "MPI_OLS_2D_ADD_LAYERS is no longer supported: use MPI_OLS_2D_MAX_ADD_LAYERS and &croco_ols/ols_2d_add_layers"
#endif
#if defined(MPI_OLS_2D_COMM_N_TIMES)
# error "MPI_OLS_2D_COMM_N_TIMES is no longer supported: use &croco_ols/ols_2d_comm_n_times"
#endif
#if defined(MPI_OLS_2D_TS_HALO_REDUCTION)
# error "MPI_OLS_2D_TS_HALO_REDUCTION is no longer supported: use &croco_ols/ols_2d_ts_halo_reduction"
#endif

/*
  Base ghost width required by the active numerical schemes.  OLS exchanges
  at least OLS_BASE_GHOST_LAYERS layers, using OLS_2D_EXCHANGE_BASE plus
  the runtime ols_2d_add_layers extra layers.  OLS_2D_EXCHANGE_BASE is 3 for
  2-D M2_HADV_UP3 because its preliminary fluxes need one more old-state
  layer.  THREE_GHOST_POINTS is set by the high-order 3D options.
*/
#if defined THREE_GHOST_POINTS || \
    (defined M2_HADV_UP3 && !defined SOLVE3D && MPI_OLS_2D_MAX_ADD_LAYERS > 0)
# define OLS_BASE_GHOST_LAYERS 3
#else
# define OLS_BASE_GHOST_LAYERS 2
#endif
#if defined M2_HADV_UP3 && !defined SOLVE3D && MPI_OLS_2D_MAX_ADD_LAYERS > 0
# define OLS_2D_EXCHANGE_BASE 3
#else
# define OLS_2D_EXCHANGE_BASE 2
#endif
#if OLS_BASE_GHOST_LAYERS > 3
# define OLS_MAX_BASE_GHOST_LAYERS OLS_BASE_GHOST_LAYERS
#else
# define OLS_MAX_BASE_GHOST_LAYERS 3
#endif

#endif /* OVERLAPPING_SCHWARZ_2D_H */
