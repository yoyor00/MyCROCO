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
#include "cppdefs.h"

!=======================================================================
!  MODULE croco_namelist_check
!
!  Purpose : Validation routines for all namelist sections.
!
!  Public entry points:
!    check_all              – call every check_xxx in order, accumulate
!                             all errors before returning
!
!  Individual check routines are not used outside this module and are
!  kept private.
!=======================================================================

MODULE croco_namelist_check
   implicit none
   private

   public :: check_all

contains

   !---------------------------------------------------------------------
   !  check_all
   !  Single entry point that runs every check_xxx in sequence.
   !  All errors are accumulated so that the user sees the full list
   !  in one run rather than stopping at the first failing section.
   !---------------------------------------------------------------------
   subroutine check_all(ierr)
      implicit none
      integer, intent(inout) :: ierr

      call check_testcase(ierr)
      call check_time_stepping(ierr)
      call check_ols(ierr)
#ifdef NBQ
      call check_time_stepping_nbq(ierr)
#endif
#ifdef SOLVE3D
      call check_croco_s_coord(ierr)
#endif
      call check_history(ierr)
#ifdef ONLINE
      call check_online(ierr)
#endif
#if defined WKB_WWAVE && defined WAVE_ROLLER
      call check_wkb_roller(ierr)
#endif
#ifdef BODYFORCE
      call check_bodyforce(ierr)
#endif
#ifdef WET_DRY
      call check_wetdry(ierr)
#endif
#ifdef ANA_PSOURCE
      call check_psource(ierr)
#endif
#ifdef DIAGNOSTICS_TS_MLD
      call check_mld_crit_type(ierr)
#endif
   end subroutine check_all

   !---------------------------------------------------------------------
   !  check_ols
   !  Validate the &croco_ols runtime parameters against the compile-time
   !  capacity and unsupported feature combinations.
   !---------------------------------------------------------------------
   subroutine check_ols(ierr)
      use param, ONLY: stdout
      use scalars, ONLY: lols_2d, ols_2d_add_layers, &
     &   ols_2d_comm_n_times, ols_2d_ts_halo_reduction
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (.not. lols_2d) return

#if MPI_OLS_2D_MAX_ADD_LAYERS > 0
      if (ols_2d_add_layers < 1 .or. &
          ols_2d_add_layers > MPI_OLS_2D_MAX_ADD_LAYERS) then
         MPI_master_only write (stdout, '(a,i4,a,i4,a)') &
            'Error - ols_2d_add_layers = ', ols_2d_add_layers, &
            ' must be in [1, ', MPI_OLS_2D_MAX_ADD_LAYERS, '].'
         ierr = ierr + 1
      end if
      if (ols_2d_add_layers + OLS_2D_EXCHANGE_BASE < &
          OLS_BASE_GHOST_LAYERS) then
         MPI_master_only write (stdout, '(a,i4,a,i4,a)') &
            'Error - ols_2d_add_layers + OLS_2D_EXCHANGE_BASE = ', &
            ols_2d_add_layers + OLS_2D_EXCHANGE_BASE, &
            ' must be >= OLS_BASE_GHOST_LAYERS = ', OLS_BASE_GHOST_LAYERS, '.'
         ierr = ierr + 1
      end if
      if (ols_2d_comm_n_times < 1) then
         MPI_master_only write (stdout, '(a,i4,a)') &
            'Error - ols_2d_comm_n_times = ', ols_2d_comm_n_times, &
            ' must be >= 1.'
         ierr = ierr + 1
      end if
      if (ols_2d_ts_halo_reduction < 0) then
         MPI_master_only write (stdout, '(a,i4,a)') &
            'Error - ols_2d_ts_halo_reduction = ', ols_2d_ts_halo_reduction, &
            ' must be >= 0.'
         ierr = ierr + 1
      end if
      if (ols_2d_add_layers < &
          ols_2d_ts_halo_reduction*(ols_2d_comm_n_times-1)+1) then
         MPI_master_only write (stdout, '(a,i4,a,i4,a)') &
            'Error - ols_2d_add_layers = ', ols_2d_add_layers, &
            ' must be >= ols_2d_ts_halo_reduction*(ols_2d_comm_n_times-1)+1 = ', &
            ols_2d_ts_halo_reduction*(ols_2d_comm_n_times-1)+1, '.'
         ierr = ierr + 1
      end if
#if defined M2_HADV_UP3 && defined SOLVE3D
      MPI_master_only write (stdout, '(a)') &
         'Error - lols_2d is not supported with M2_HADV_UP3 and SOLVE3D.'
      ierr = ierr + 1
#endif
#if defined M2_HADV_UP3 && !defined SOLVE3D
      if (ols_2d_comm_n_times > 1 .and. &
          ols_2d_ts_halo_reduction < 2) then
         MPI_master_only write (stdout, '(a,i4,a)') &
            'Error - M2_HADV_UP3 requires '// &
            'ols_2d_ts_halo_reduction >= 2 when '// &
            'ols_2d_comm_n_times > 1, got ', &
            ols_2d_ts_halo_reduction, '.'
         ierr = ierr + 1
      end if
#endif
#if defined AGRIF
      MPI_master_only write (stdout, '(a)') &
         'Error - lols_2d is not supported with AGRIF.'
      ierr = ierr + 1
#endif
#else
      MPI_master_only write (stdout, '(a)') &
         'Error - lols_2d=.true. requires an MPI build with '// &
         'MPI_OLS_2D_MAX_ADD_LAYERS > 0.'
      ierr = ierr + 1
#endif

   end subroutine check_ols

   !---------------------------------------------------------------------
   !  check_testcase
   !  Validates testcase_name against the list of known test-case names.
   !  An empty name ('') is always valid (realistic / no dispatch needed).
   !  Known sub-variants (e.g. CANYON_STRAT, ESTUARY_SQUARE) are accepted
   !  alongside their parent name.
   !---------------------------------------------------------------------
   subroutine check_testcase(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: testcase_name
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      logical :: found
      character(len=64) :: tc

      tc = adjustl(testcase_name)
      if (len_trim(tc) == 0) return     ! empty → realistic config, always OK

      ! Canonical test-case names (including known sub-variants).
      ! SELECT CASE avoids a large array constructor that trips AGRIF conv.
      select case (trim(tc))
      ! ── analytic idealised ─────────────────────────────────────────────
      case ('ACOUSTIC', 'BASIN', &
            'CANYON', 'CANYON_STRAT', &
            'EQUATOR', &
            'GRAV_ADJ', &
            'IGW', &
            'INNERSHELF', 'INNERSHELF_EKMAN', &
            'INTERNAL', &
            'ISOLITON', &
            'ANA_JET', &
            'KH_INST', 'KH_INST3D', 'KH_INSTY', &
            'KILPATRICK', &
            'MOVING_BATHY', &
            'OVERFLOW', &
            'SANDBAR', 'SANDBAR_OFFSHORE', 'SANDBAR_ONSHORE', &
            'SEAMOUNT', &
            'SHELFRONT', &
            'SHOREFACE', &
            'SOLITON', &
            'SWASH', &
            'TANK', 'TANKY', &
            'THACKER', 'THACKER_2DV', &
            'TIDAL_FLAT', &
            'TS_HADV_TEST', 'TS_HADV_TEST_DIAG', &
            'TS_HADV_TEST_ROT', 'TS_HADV_TEST_PER', &
            'UPWELLING', &
            'VORTEX', &
      ! ── wave / nearshore ───────────────────────────────────────────────
            'RIP', 'RIP_TOPO_2D', 'BISCA', 'GRANDPOPO', &
            'FLASH_RIP', &
      ! ── sediment / morphodynamics ──────────────────────────────────────
            'ANA_DUNE', &
            'DUNE', 'DUNE3D', &
            'ESTUARY', 'ESTUARY_SQUARE', &
            'RIVER', &
            'SEAGRASS', &
            'SED_TOY', 'SED_TOY_CONSOLID', 'SED_TOY_FLOC_0D', &
            'SED_TOY_FLOC_1D', 'SED_TOY_RESUSP', 'SED_TOY_ROUSE', &
      ! ── single-column sub-variants ─────────────────────────────────────
            'SC_KATO_PHILLIPS', 'SC_WILLIS_DEARDORFF', 'SC_DIURNAL_CYCLE', &
            'SC_FORCED_EKBBL', 'SC_FORCED_DBLEEK', &
            'SC_FORCED_NONROTBBL', 'SC_FORCED_OSCNONROTBBL')
         found = .true.
      case default
         found = .false.
      end select

      if (.not. found) then
         MPI_master_only write (stdout, '(a,a,a)') &
            'Warning - testcase_name = ''', trim(tc), &
            ''' is not in the list of known test cases. ' // &
            'Analytical routines (ANA_GRID, ANA_INITIAL, ANA_VMIX) ' // &
            'may fall through to their ''case default'' branch.'
      end if

   end subroutine check_testcase

   !---------------------------------------------------------------------
   !  check_time_stepping
   !---------------------------------------------------------------------
   subroutine check_time_stepping(ierr)
      use param, ONLY: stdout, NWEIGHT
      use croco_namelist, ONLY: dt, ndtfast
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (dt == 0.0) then
         MPI_master_only write (stdout, '(a,f10.1)') &
            'Error - Null baroclinic time step dt: ', dt
         ierr = ierr + 1
      end if

      if (NWEIGHT < (2*ndtfast - 1)) then
         MPI_master_only write (stdout, '(a,i0)') &
            'Error - Number of 2D time steps (2*ndtfast-1): ', 2*ndtfast - 1
         MPI_master_only write (stdout, '(a,i0)') &
            '        exceeds barotropic weight dimension NWEIGHT: ', NWEIGHT
         ierr = ierr + 1
      end if

#ifndef SOLVE3D
      if (ndtfast > 1) then
         MPI_master_only write (stdout, '(a,i0)') &
            'Error - ndtfast must be 1 for a shallow water (2D) set-up: ', ndtfast
         ierr = ierr + 1
      end if
#endif

   end subroutine check_time_stepping

#ifdef NBQ
   !---------------------------------------------------------------------
   !  check_time_stepping_nbq
   !---------------------------------------------------------------------
   subroutine check_time_stepping_nbq(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: csound_nbq, visc2_nbq
#  if defined MPI
      use scalars, ONLY: mynode
#  endif
      implicit none
      integer, intent(inout) :: ierr

      if (csound_nbq > 1500.0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - NBQ pseudo-acoustic speed csound_nbq = ', csound_nbq, &
            ' must not exceed real acoustic speed (1500 m/s).'
         ierr = ierr + 1
      end if

      if (visc2_nbq < 0.0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - NBQ bulk viscosity visc2_nbq = ', visc2_nbq, &
            ' must be positive.'
         ierr = ierr + 1
      end if

      ! NOTE: the check csound_nbq > 5*sqrt(g*hmax) requires hmax which
      ! is not yet available at namelist-reading time. It should be moved
      ! to the model initialisation phase once hmax is known.

   end subroutine check_time_stepping_nbq
#endif /* NBQ */

#ifdef SOLVE3D
   !---------------------------------------------------------------------
   !  check_nml_croco_s_coord
   !---------------------------------------------------------------------
   subroutine check_croco_s_coord(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: theta_s, theta_b, hc
#  if defined MPI
      use scalars, ONLY: mynode
#  endif
      implicit none
      integer, intent(inout) :: ierr

      if (theta_s < 0.d0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - S-coord surface control parameter theta_s = ', theta_s, &
            ' must be positive.'
         ierr = ierr + 1
      end if
      if (theta_s > 20.d0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - S-coord surface control parameter theta_s = ', theta_s, &
            ' is too large. It should not exceed 20.'
         ierr = ierr + 1
      end if
      if (theta_b < 0.d0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - S-coord bottom control parameter theta_b = ', theta_b, &
            ' must be positive.'
         ierr = ierr + 1
      end if
      if (hc < 0.d0) then
         MPI_master_only write (stdout, *) &
            'Error - S-coordinate surface/bottom layer width used in', &
            'vertical coordinate stretching hc = ', hc, &
            ' must be positive.'
         ierr = ierr + 1
      end if

   end subroutine check_croco_s_coord
#endif /* SOLVE3D */

   !---------------------------------------------------------------------
   !  check_history
   !---------------------------------------------------------------------
   subroutine check_history(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: nwrt, nrpfhis
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (nwrt <= 0) then
         MPI_master_only write (stdout, *) &
            'Error - History output frequency nwrt must be > 0: ', nwrt
         ierr = ierr + 1
      end if

      if (nrpfhis < -1) then
         MPI_master_only write (stdout, *) &
            'Error - nrpfhis must be >= -1: ', nrpfhis
         ierr = ierr + 1
      end if

   end subroutine check_history

#ifdef ONLINE
   !---------------------------------------------------------------------
   !  check_online
   !---------------------------------------------------------------------
   subroutine check_online(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: pathbulk, yearnum, monthnum, yearend, &
                                 monthend, recordsperday
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (len_trim(pathbulk) == 0) then
         MPI_master_only write (stdout, '(a)') &
            'Error - pathbulk is empty in &croco_online.'
         ierr = ierr + 1
      end if

      if (monthnum < 1 .or. monthnum > 12) then
         MPI_master_only write (stdout, '(a,i0,a)') &
            'Error - monthnum = ', monthnum, ' must be in [1, 12] in &croco_online.'
         ierr = ierr + 1
      end if
      if (monthend < 1 .or. monthend > 12) then
         MPI_master_only write (stdout, '(a,i0,a)') &
            'Error - monthend = ', monthend, ' must be in [1, 12] in &croco_online.'
         ierr = ierr + 1
      end if
      if (recordsperday < 1) then
         MPI_master_only write (stdout, '(a,i0,a)') &
            'Error - recordsperday = ', recordsperday, ' must be >= 1 in &croco_online.'
         ierr = ierr + 1
      end if
      if ((yearend < yearnum) .or. &
          (yearend == yearnum .and. monthend < monthnum)) then
         MPI_master_only write (stdout, '(a,i0,a,i0,a,i0,a,i0,a)') &
            'Error - end date (', yearend, '/', monthend, &
            ') is before start date (', yearnum, '/', monthnum, &
            ') in &croco_online.'
         ierr = ierr + 1
      end if

   end subroutine check_online
#endif /* ONLINE */

#if defined WKB_WWAVE && defined WAVE_ROLLER
   !---------------------------------------------------------------------
   !  check_wkb_roller
   !---------------------------------------------------------------------
   subroutine check_wkb_roller(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: wkb_roller
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      ! if (wkb_roller < 0.d0 .or. wkb_roller > 1.d0) then
      !    MPI_master_only write (stdout, '(a,f12.4,a)') &
      !       'Error - wkb_roller = ', wkb_roller, &
      !       ' must be in [0, 1].'
      !    ierr = ierr + 1
      ! end if
      ! TODO Check this, in SANDBAR, wkb_roller is 1.8..., cf work_item #533
      ! not coherent with the commented-out check below:
      !     # ifdef WAVE_ROLLER
      !           MPI_master_only write(stdout,'(/1x,A,2(/3x,f10.4,2x,A))')
      !      &  'Svenden (1984) surface roller model parameters.',
      !      &   wkb_rsb,   'wkb_rsb     sin(beta) roller dissipation',
      !      &   wkb_roller,'wkb_roller  breaking contrib to roller: [0,1]'
      !     # endif



   end subroutine check_wkb_roller
#endif /* WKB_WWAVE && WAVE_ROLLER */

#ifdef BODYFORCE
   !---------------------------------------------------------------------
   !  check_bodyforce
   !---------------------------------------------------------------------
   subroutine check_bodyforce(ierr)
      use param, ONLY: stdout, N
      use croco_namelist, ONLY: levsfrc, levbfrc
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (levsfrc < 1 .or. levsfrc > N) then
         MPI_master_only write (stdout, '(a,i4,a)') &
            'Error - levsfrc = ', levsfrc, &
            ' must be in [1, N].'
         ierr = ierr + 1
      end if
      if (levbfrc < 1 .or. levbfrc > N) then
         MPI_master_only write (stdout, '(a,i4,a)') &
            'Error - levbfrc = ', levbfrc, &
            ' must be in [1, N].'
         ierr = ierr + 1
      end if

   end subroutine check_bodyforce
#endif /* BODYFORCE */

#ifdef WET_DRY
   !---------------------------------------------------------------------
   !  check_wetdry
   !---------------------------------------------------------------------
   subroutine check_wetdry(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: D_wetdry
#if defined MRL_WCI && defined WAVE_DRY
      use croco_namelist, ONLY: D_wavedry
#endif
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (D_wetdry <= 0.0) then
         MPI_master_only write (stdout, '(a,f12.4,a)') &
            'Error - Critical wetting/drying depth D_wetdry = ', D_wetdry, &
            ' must be positive.'
         ierr = ierr + 1
      end if

#if defined MRL_WCI && defined WAVE_DRY
      if (D_wavedry <= D_wetdry) then
         MPI_master_only write (stdout, '(a,f12.4,a,f12.4)') &
            'Error - Wave-drying depth D_wavedry = ', D_wavedry, &
            ' must exceed critical wetting/drying depth D_wetdry = ', D_wetdry
         ierr = ierr + 1
      end if
#endif

   end subroutine check_wetdry
#endif /* WET_DRY */

#ifdef ANA_PSOURCE
   !---------------------------------------------------------------------
   !  check_psource
   !---------------------------------------------------------------------
   subroutine check_psource(ierr)
      use param, ONLY: stdout, Msrc
      use croco_namelist, ONLY: psource_Nsrc
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      if (psource_Nsrc < 0 .or. psource_Nsrc > Msrc) then
         MPI_master_only write (stdout, '(a,i4,a,i4,a)') &
            'Error - psource_Nsrc = ', psource_Nsrc, ' must be in [0, Msrc=', Msrc, '].'
         ierr = ierr + 1
      end if
   end subroutine check_psource
#endif /* ANA_PSOURCE */

#ifdef DIAGNOSTICS_TS_MLD
   !---------------------------------------------------------------------
   !  check_nml_mld_crit_type
   !---------------------------------------------------------------------
   subroutine check_mld_crit_type(ierr)
      use param, ONLY: stdout
      use croco_namelist, ONLY: mld_crit_type
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(inout) :: ierr

      logical :: found
      character(len=64) :: mld_crit

      mld_crit = adjustl(mld_crit_type)

      ! MLD criteria types
      select case (trim(mld_crit_type))
      case ('turbulence', 'density','temperature','hbl')
         found = .true.
      case default
         found = .false.
      end select

      if (.not. found) then
         MPI_master_only write (stdout, '(a,a,a)') &
            'Error - mld_crit_type = ''', trim(mld_crit), &
            ''' is not in the list of known criteria. Should be turbulence, hbl, density or temperature. ' 
         ierr = ierr + 1
      end if

   end subroutine check_mld_crit_type


#endif /* DIAGNOSTICS_TS_MLD */
END MODULE croco_namelist_check
