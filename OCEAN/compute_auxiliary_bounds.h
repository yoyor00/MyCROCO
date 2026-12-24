!======================================================================
! CROCO is derived from the ROMS-AGRIF branch of ROMS.
! ROMS-AGRIF was developed by IRD and Inria. CROCO also inherits
! from the UCLA branch (Shchepetkin et al.) and the Rutgers
! University branch (Arango et al.), both under MIT/X style license.
! Copyright (C) 2005-2026 CROCO Development Team
! License: CeCILL-2.1 - see LICENSE.txt
!
! CROCO website : https://www.croco-ocean.org
!======================================================================
!
/* Auxiliary module "compute_auxiliary_bounds.h":
---------------------------------------------------------------
  Compute derived bounds for the loop indices over a subdomain
 "tile". The extended bounds [labelled by suffix R] are designed
 to cover also the outer ghost points, if the subdomain "tile" is
 adjacent to the PHYSICAL boundary.

 NOTE: IstrR,IendR,JstrR,JendR computed by this module DO NOT COVER
 ghost points associated with the internal computational boundaries
 of MPI subdomains.

   This module also computes loop-bounds for U- and V-type variables
 which belong to the interior of the computational domain. These
 are labelled by suffixes U,V and they step one grid point inward
 from the side of the subdomain adjacent to the physical boundary.
   Conversely, for an internal subdomain [which does not have
 segments of the physical boundary] all variables with suffixes
 R,U,V are set to the same values are the corresponding non-suffixed
 variables.
   Because this module also contains type declarations for these
 bounds, it must be included just after the last type declaration
 inside a subroutine, but before the first executable statement.
*/


      integer IstrR,IendR,JstrR,JendR

#ifdef EW_PERIODIC
! `IstrO` is the OLS-extended tile (and plain `Istr` without OLS)
# define IstrU IstrO
#else
      integer IstrU
#endif
#ifdef NS_PERIODIC
# define JstrV JstrO
#else
      integer JstrV
#endif


#if MPI_OLS_2D_MAX_ADD_LAYERS > 0
      integer :: IstrO, IendO, JstrO, JendO
      integer :: ols_barotropic_timestep, ols_aux_layers

      ols_barotropic_timestep = 0
      ols_aux_layers = 0
      if (lols_2d) then
# ifdef SOLVE3D
        if (iif.ge.1) then
          ols_barotropic_timestep = MOD(MAX(0,iif-1),
     &                    MAX(1,ols_2d_comm_n_times))
        endif
# else
        ols_barotropic_timestep = MOD(MAX(0,iic-1),
     &                  MAX(1,ols_2d_comm_n_times))
# endif
        ols_aux_layers = ols_2d_add_layers
     &       - ols_2d_ts_halo_reduction*ols_barotropic_timestep
        if (ols_aux_layers.lt.0) ols_aux_layers = 0
      endif

# ifdef MPI_OLS_2D_EXTEND_IJ
#  ifdef EW_PERIODIC
      IstrO = Istr - ols_aux_layers
      IendO = Iend + ols_aux_layers
#  else
      IstrO = Istr
      IendO = Iend
      if (.not. (WESTERN_EDGE)) IstrO = IstrO - ols_aux_layers
      if (.not. (EASTERN_EDGE)) IendO = IendO + ols_aux_layers
#  endif
#  ifdef NS_PERIODIC
      JstrO = Jstr - ols_aux_layers
      JendO = Jend + ols_aux_layers
#  else
      JstrO = Jstr
      JendO = Jend
      if (.not. (SOUTHERN_EDGE)) JstrO = JstrO - ols_aux_layers
      if (.not. (NORTHERN_EDGE)) JendO = JendO + ols_aux_layers
#  endif
# else
      IstrO = Istr
      IendO = Iend
      JstrO = Jstr
      JendO = Jend
# endif

# define Istr_ IstrO
# define Iend_ IendO
# define Jstr_ JstrO
# define Jend_ JendO
#else
#  define IstrO Istr
#  define IendO Iend
#  define JstrO Jstr
#  define JendO Jend
#  define Istr_ Istr
#  define Iend_ Iend
#  define Jstr_ Jstr
#  define Jend_ Jend
#endif

      if (WESTERN_EDGE) then
#ifdef EW_PERIODIC
        IstrR=Istr_-2
#else
        IstrR=Istr_-1
        IstrU=Istr_+1
#endif
      else
        IstrR=Istr_
#ifndef EW_PERIODIC
        IstrU=Istr_
#endif
      endif

      if (EASTERN_EDGE) then
#ifdef EW_PERIODIC
        IendR=Iend_+2
#else
        IendR=Iend_+1
#endif
      else
        IendR=Iend_
      endif

      if (SOUTHERN_EDGE) then
#ifdef NS_PERIODIC
        JstrR=Jstr_-2
#else
        JstrR=Jstr_-1
        JstrV=Jstr_+1
#endif
      else
        JstrR=Jstr_
#ifndef NS_PERIODIC
        JstrV=Jstr_
#endif
      endif

      if (NORTHERN_EDGE) then
#ifdef NS_PERIODIC
        JendR=Jend_+2
#else
        JendR=Jend_+1
#endif
      else
        JendR=Jend_
      endif

#undef Istr_
#undef Iend_
#undef Jstr_
#undef Jend_
