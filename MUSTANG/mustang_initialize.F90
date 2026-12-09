! Copyright (C) 2022-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_SUBSTANCE_MUSTANG.txt

MODULE mustang_initialize

#include "cppdefs.h"

#ifdef MUSTANG

!&E============================================================================
!&E                   ***  MODULE  mustang_initialize  ***
!&E
!&E ** Purpose : concerns all subroutines related to module MUSTANG
!&E              initialization
!&E
!&E ** Description :
!&E     subroutine mustang_init           ! initialize the
!&E                                         parameters of sediment module
!&E                                       ! and the sediment layers
!&E     subroutine mustang_compatibility  ! check compatibility
!&E                                         between the various parameters
!&E     subroutine mustang_sedinit        ! initialize the sediment if not
!&E                                         from file
!&E     subroutine mustang_init_param     ! initialize the settling velocity
!&E                                         of sand variables and erosion
!&E                                         parameters
!&E     subroutine mustang_init_output    ! initialize dimensions of output
!&E                                         tables
!&E     subroutine mustang_morphoinit      ! initialize
!&E
!&E============================================================================
    !! * Modules used
   USE mustang_com
   USE mustang_core, ONLY: mustang_E0sand
   USE mustang_core, ONLY: mustang_comp_poro_mixsed
   USE substance_com
   USE substance_hydro_interface
   USE croco_namelist, ONLY: sedname_must, rho0, testcase_name
   USE flocmod, ONLY: flocmod_alloc, flocmod_init
   USE flocmod, ONLY: f_ws, f_diam, f_vol, f_rho, f_mass
   USE mustang_nml, ONLY: mustang_readnml, mustang_param_log

   IMPLICIT NONE

    !! * Accessibility
   PUBLIC mustang_init
   PUBLIC mustang_morphoinit
#if defined MORPHODYN
   PUBLIC mustang_morphoinit_dh
#endif

   PRIVATE

    !! * Local declarations

   ! logging IO
   INTEGER :: ierrorlog, iwarnlog, iscreenlog

CONTAINS

!!=============================================================================
   SUBROUTINE mustang_init(ifirst, ilast, jfirst, jlast, &
                           h0fondin, z0hydro, WATER_CONCENTRATION)
      !&E------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_init  ***
      !&E
      !&E ** Purpose : initialize the sediment parameters and variables
      !&E
      !&E ** Description : called at the beginning of the simulation
      !&E
      !&E ** Called by : mustang_init_main
      !&E
      !&E------------------------------------------------------------------------
   !! * Modules used
      USE mustang_dredging, ONLY: dredging_init_param
      USE mustang_coupler, ONLY: coupl_conv2MUSTANG
      USE mustang_core, ONLY: sed_mustang_comp_z0hydro
      USE mustang_core, ONLY: sed_mustang_split_surflayer
      USE mustang_croco, ONLY: sed_bottom_slope

    !! * Arguments
      INTEGER, INTENT(IN)                    :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), INTENT(IN)              :: h0fondin
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(INOUT) :: z0hydro
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, N, 3, NT), INTENT(IN) :: WATER_CONCENTRATION

   !! * Local declarations
      INTEGER   :: i, j, k, iv, isplit
      CHARACTER(len=lchain) :: filepc_user
      INTEGER               :: lstr
      INTEGER               :: lenstr
      REAL(KIND=rsh)        :: sommud, cvolgrvsan, cvolp
      LOGICAL :: l_0Dcase
      REAL(KIND=rsh)        :: mass_tot, poro_mud_new, crel_mud_new, poro_kij, poro_raw, cfac
      REAL(KIND=rsh), DIMENSION(nvpc) :: frac_sed
      REAL(KIND=rsh), DIMENSION(1:nvp) :: mass_sed
      LOGICAL :: l_poro_ini_warned

      ierrorlog = stdout
      iwarnlog = stdout
      iscreenlog = stdout
    !! * Executable part
      h0fond = h0fondin

      ! Read user namelist (default values are set directly in mustang_com)
      lstr = lenstr(sedname_must)
      filepc_user = sedname_must(1:lstr)
      CALL mustang_readnml(filepc_user)

      ! Allocate tables
      CALL mustang_alloc()

      ! Initialize MUSTANG parameters from namelist
      CALL mustang_init_param()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Check CPP keys and parameters for compatibility
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      CALL mustang_compatibility(ifirst, ilast, jfirst, jlast)

      ! Floculation module
      IF (l_flocmod) THEN
         CALL flocmod_alloc(nv_mud)
         l_0Dcase = (trim(testcase_name) == 'SED_TOY_FLOC_0D')
         CALL flocmod_init(l_ADS, l_ASH, l_COLLFRAG, &
                           f_dp0, f_nf, f_nb_frag, f_alpha, f_beta, f_ater, &
                           f_ero_frac, f_ero_nbfrag, f_ero_iv, f_mneg_param, &
                           f_collfragparam, f_dmin_frag, f_cfcst, f_fp, f_fy, &
                           f_clim, diam_sed(imud1:nvpc), ros(imud1:nvpc), &
                           rho0, l_0Dcase, ierrorlog)
      END IF

      CALL dredging_init_param(ifirst, ilast, jfirst, jlast)

      ! Information on screen
      CALL mustang_param_log(iscreenlog)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Recovery of concentrations at the bottom layer
      ! which could be used to initiate concentrations in the sediment
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! here iappel = 0
      ! only WATER_CONCENTRATION, SALINITY_MOD, TEMPERATURE_MOD are used
      CALL coupl_conv2MUSTANG(ifirst, ilast, jfirst, jlast, 0, WATER_CONCENTRATION)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Evaluation of slope for bedload
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_bedload) THEN
#if defined MORPHODYN
         it_morphoYes = 0
#endif
         CALL sed_bottom_slope(ifirst, ilast, jfirst, jlast, h)
      END IF

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Definition of initial conditions in sediment
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_unised) THEN
         CALL mustang_sedinit(ifirst, ilast, jfirst, jlast, h)
      ELSE
         CALL mustang_init_fromfile
      END IF

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Porosity estimation
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      l_poro_ini_warned = .FALSE.
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (ksma(i, j) .NE. 0) THEN

               IF (l_splitlayersurf) THEN
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !! Splitting surface layers if too thick
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                  isplit = 0
                  DO k = ksma(i, j), ksma(i, j) - nlayer_surf_sed + 1, -1
                     IF (k > ksmi(i, j)) THEN
                        IF (dzs(k, i, j) > dzsmax(i, j) + 5.0_rsh*dzsmin) isplit = 1
                     END IF
                  END DO
                  IF (isplit == 1) THEN
                     CALL sed_mustang_split_surflayer(i, j, ksma(i, j))
                  END IF
               END IF

               DO k = ksmi(i, j), ksma(i, j)
                  c_sedtot(k, i, j) = SUM(cv_sed(igrav1:imud2, k, i, j))
                  ! porosity re-derived from cv_sed/dzs exactly as
                  ! sed_MUSTANG_fusion does it (per-class density, not a
                  ! single ros(1) for the whole mix): this must hold on
                  ! both cold start and restart, since poro/poro_mud/
                  ! crel_mud are not themselves saved in the restart file
                  cvolp = 0.0_rsh
                  DO iv = 1, nvp
                     cvolp = cvolp + cv_sed(iv, k, i, j)*typart(iv)/ros(iv)
                  END DO
                  poro(k, i, j) = 1.0_rsh - cvolp
                  poro_raw = poro(k, i, j)

                  ! crel_mud/poro_mud always re-derived too, regardless of
                  ! poro_option: e.g. read directly as cmudr by erosion's
                  ! threshold computation when l_erosion_by_class=.true.
                  sommud = 0.0_rsh
                  DO iv = imud1, imud2
                     sommud = sommud + cv_sed(iv, k, i, j)
                  END DO
                  cvolgrvsan = 0.0_rsh
                  DO iv = igrav1, isand2
                     cvolgrvsan = cvolgrvsan + cv_sed(iv, k, i, j)/ros(iv)
                  END DO
                  crel_mud(k, i, j) = sommud/(1.0_rsh - cvolgrvsan)
                  IF (crel_mud(k, i, j) == 0.0_rsh) THEN
                     poro_mud_new = 0.0_rsh
                  ELSE
                     poro_mud_new = 1.0_rsh - crel_mud(k, i, j)/ros(1)
                  END IF
                  poro_mud(k, i, j) = poro_mud_new

                  ! poro itself: for poro_option=1 the simple cvolp-derived
                  ! formula above already matches MUSTANG_porosity's own
                  ! consolidation-safe behavior, so it is left as-is here;
                  ! poro_option=2/3 go through the same closure law used
                  ! everywhere else instead
                  IF (poro_option .NE. 1) THEN
                     crel_mud_new = crel_mud(k, i, j)
                     mass_tot = 0.0_rsh
                     DO iv = igrav1, imud2
                        mass_sed(iv) = cv_sed(iv, k, i, j)*dzs(k, i, j)
                        mass_tot = mass_tot + mass_sed(iv)
                     END DO
                     IF (mass_tot .GT. 0.0_rsh) THEN
                        DO iv = igrav1, imud2
                           frac_sed(iv) = mass_sed(iv)/mass_tot
                        END DO
                        CALL mustang_comp_poro_mixsed(frac_sed, poro_mud_new, &
                                                      crel_mud_new, poro_kij)
                        poro(k, i, j) = poro_kij

                        ! the initial concentration (cseduni/cini_sed_n, or a
                        ! restart file) is read as-is: it is no longer rescaled
                        ! to match poro_kij.
                        ! warn once if the concentration this implies is more
                        ! than 1% off the one consistent with poro_kij, and
                        ! tell the user what concentration would be consistent
                        cfac = (1.0_rsh - poro_kij)/(1.0_rsh - poro_raw)
                        IF (.NOT. l_poro_ini_warned .AND. ABS(cfac - 1.0_rsh) > 0.01_rsh) THEN
                           MPI_master_only WRITE (iwarnlog, '(/1x,A)') &
                              'MUSTANG WARNING: initial sediment concentration is not consistent with the porosity law'
                           MPI_master_only WRITE (iwarnlog, '(1x,A,I0,A,I0,A,I0,A)') &
                              '  (first seen at i=', i, ', j=', j, ', k=', k, ')'
                           MPI_master_only WRITE (iwarnlog, '(1x,A,F8.4)') &
                              '  porosity implied by the given concentration = ', poro_raw
                           MPI_master_only WRITE (iwarnlog, '(1x,A,F8.4)') &
                              '  vs. equilibrium porosity from mustang = ', poro_kij
                           MPI_master_only WRITE (iwarnlog, '(1x,A,F10.3,A)') &
                              '  total sediment concentration provided = ', c_sedtot(k, i, j), ' kg/m3'
                           MPI_master_only WRITE (iwarnlog, '(1x,A,F10.3,A)') &
                              '  a consistent value would be ', c_sedtot(k, i, j)*cfac, ' kg/m3'
                           MPI_master_only WRITE (iwarnlog, '(1x,A)') &
                              '  => for a uniform bed (l_unised), rescale cseduni to this value (cini_sed_n fractions unchanged)'
                           l_poro_ini_warned = .TRUE.
                        END IF
                     END IF
                  END IF
               END DO
            ELSE
               poro(:, i, j) = 0.0_rsh
               crel_mud(:, i, j) = 0.0_rsh
               poro_mud(:, i, j) = 0.0_rsh
            END IF
         END DO
      END DO

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Evaluation of Z0_hydro if l_z0_coupl_init
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_z0hydro_coupl_init) THEN
         CALL sed_mustang_comp_z0hydro(ifirst, ilast, jfirst, jlast, z0hydro)
      END IF

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Initialization of output tables
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      CALL mustang_init_output

   END SUBROUTINE mustang_init
!!===========================================================================

   SUBROUTINE mustang_compatibility(ifirst, ilast, jfirst, jlast)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_compatibility  ***
      !&E
      !&E ** Purpose : verifies compatibility between the various parameters (sedim)
      !&E
      !&E ** Description :
      !&E
      !&E ** Called by : mustang_init
      !&E
      !&E ** External calls : tool_datosec()
      !&E
      !&E--------------------------------------------------------------------------
    !! * Arguments
      INTEGER, INTENT(IN) :: ifirst, ilast, jfirst, jlast

    !! * Local declarations
      INTEGER   :: iv, iv2, isubs, i, j
      REAL(rsh) :: rohomog

      ! l_fluxwat_IWS (water fluxes through the sediment/water interface from
      ! erosion/settling/consolidation) is not available yet in CROCO
      IF (l_fluxwat_IWS) THEN
         MPI_master_only WRITE (ierrorlog, *) '****************************'
         MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
         MPI_master_only WRITE (ierrorlog, *) ' You have chosen l_fluxwat_IWS = .true.'
         MPI_master_only WRITE (ierrorlog, *) ' This option is not yet implemented in CROCO'
         MPI_master_only WRITE (ierrorlog, *) ' (it still needs to be migrated from MARS).'
         MPI_master_only WRITE (ierrorlog, *) ' Please set l_fluxwat_IWS = .false. in namsedim_diss.'
         MPI_master_only WRITE (ierrorlog, *)
         STOP 1
      END IF

      ! test dissolved variables in sediment must be used with l_fluxwat_IWS
      IF (.not. l_fluxwat_IWS .and. l_diss_insed) THEN
         MPI_master_only WRITE (iwarnlog, *) '****************************'
         MPI_master_only WRITE (iwarnlog, *) '  WARNING    '
         MPI_master_only WRITE (iwarnlog, *) &
            ' You are using l_fluxwat_IWS = .false. '
         MPI_master_only WRITE (iwarnlog, *) &
            ' So you are not taking into account water fluxes threw water/sediment interface '
         MPI_master_only WRITE (iwarnlog, *) &
            ' which are generated by erosion/ settling/ consolidation..'
         MPI_master_only WRITE (iwarnlog, *) &
            ' AND you are using l_diss_insed = .true. '
         MPI_master_only WRITE (iwarnlog, *) &
            ' so you want to simulate dissolved variables in sediment'
         MPI_master_only WRITE (iwarnlog, *) &
            ' You will have probably conservativity problems '
         MPI_master_only WRITE (iwarnlog, *) &
            ' If you simulate dissolved variables in water AND in sediment, set l_fluxwat_IWS = .true. '
      END IF

      IF (l_flocmod .AND. .not. l_ADS .and. .not. l_ASH) THEN
         MPI_master_only WRITE (ierrorlog, *) '****************************'
         MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
         MPI_master_only write (ierrorlog, *) ' FLOCMOD incompatible flocculation kernel options : '
         MPI_master_only write (ierrorlog, *) ' l_ADS=', l_ADS
         MPI_master_only write (ierrorlog, *) ' l_ASH=', l_ASH
         MPI_master_only write (ierrorlog, *) ' Simulation stopped'
         STOP 1
      END IF

      ! test compatibility tocd /consolidation
      IF (l_consolid) THEN
         MPI_master_only WRITE (iwarnlog, *) '****************************'
         MPI_master_only WRITE (iwarnlog, *) '  WARNING    '
         MPI_master_only WRITE (iwarnlog, *) ' You are taking into account CONSOLIDATION PROCESS'
         MPI_master_only WRITE (iwarnlog, *) ' and fresh deposit concentration (cfreshmud) = ', cfreshmud
         MPI_master_only WRITE (iwarnlog, *) &
            ' and critical stress of deposition (tocd) of each sand and mud variable are equal to :'
         DO isubs = imud1, imud2
            MPI_master_only WRITE (iwarnlog, *) &
               ' variable', name_var(isubs), '  tocd=', tocd(isubs)
         END DO
         MPI_master_only WRITE (iwarnlog, *) &
            ' If cfreshmud is big (> 100), you have to choose a tocd between 1 and 10'
         MPI_master_only WRITE (iwarnlog, *) &
            ' otherwise you have to choose a tocd > 10 or 20'

      ELSE
         DO isubs = isand2 + 1, nvp
            IF (tocd(isubs) > 1.5) THEN
               MPI_master_only WRITE (iwarnlog, *) '****************************'
               MPI_master_only WRITE (iwarnlog, *) '  WARNING    '
               MPI_master_only WRITE (iwarnlog, *) ' You are not taking into account CONSOLIDATION PROCESS'
               MPI_master_only WRITE (iwarnlog, *) ' fresh deposit concentration (cfreshmud) = ', cfreshmud
               MPI_master_only WRITE (iwarnlog, *) ' and critical stress of deposition (tocd) of isusb=', isubs, &
                  ' exceed 1.5 Pa :', tocd(isubs)
               MPI_master_only WRITE (iwarnlog, *) ' it should be smaller (0.5 to 1 ?) '
            END IF
         END DO
      END IF

      ! test ros homogen for sand in all cases
      IF (l_consolid) THEN
         rohomog = ros(irk_fil(1))
         DO iv = 2, nvpc
            IF (ros(irk_fil(iv)) .NE. rohomog) THEN
               MPI_master_only WRITE (ierrorlog, *) '****************************'
               MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
               MPI_master_only WRITE (ierrorlog, *) ' You are taking into account CONSOLIDATION PROCESS'
               MPI_master_only WRITE (ierrorlog, *) ' and you must have same density for all constitutive particles'
               MPI_master_only WRITE (ierrorlog, *) ' It is not the case : (see in substance file) '
               MPI_master_only WRITE (ierrorlog, *) ' ros(1) = ', ros(irk_fil(1))
               MPI_master_only WRITE (ierrorlog, *) ' ros(', irk_fil(iv), ') = ', ros(irk_fil(iv))
               STOP 1
            END IF
         END DO
      ELSE
         IF (isand2 > isand1) THEN
            rohomog = ros(irk_fil(isand1))
            DO iv = isand1 + 1, isand2
               IF (ros(irk_fil(iv)) .NE. rohomog) THEN
                  MPI_master_only WRITE (ierrorlog, *)
                  MPI_master_only WRITE (ierrorlog, *) '****************************'
                  MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
                  MPI_master_only WRITE (ierrorlog, *) ' you must have same density for all sand particles'
                  MPI_master_only WRITE (ierrorlog, *) ' It is not the case : (see in substance file) '
                  MPI_master_only WRITE (ierrorlog, *) ' ros(1) = ', ros(irk_fil(isand1))
                  MPI_master_only WRITE (ierrorlog, *) ' ros(', irk_fil(iv), ') = ', ros(irk_fil(iv))
                  STOP 1
               END IF
               DO iv2 = isand1, iv
                  IF (diam_sed(irk_fil(iv)) > diam_sed(irk_fil(iv2))) THEN
                     MPI_master_only WRITE (ierrorlog, *) '****************************'
                     MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
                     MPI_master_only WRITE (ierrorlog, *) ' The "SAND" variables should be stored in substance file '
                     MPI_master_only WRITE (ierrorlog, *) ' in order of decreasing diameters'
                     MPI_master_only WRITE (ierrorlog, *) ' (the coarsest sand to the finest sand)'
                     MPI_master_only WRITE (ierrorlog, *) ' It is not the case : (see in substance file) '
                     STOP 1
                  END IF
               END DO
            END DO
         END IF
      END IF

! test compatibility key_BLOOM_insed
#if defined key_BLOOM_insed && ! defined key_oxygen
      MPI_master_only WRITE (ierrorlog, *) '****************************'
      MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
      MPI_master_only WRITE (ierrorlog, *) ' It is not possible to use CPP key : key_BLOOM_insed  without the key_oxygen'

      STOP 1
#endif

! test consolidation/poro_option compatibility : poro_option=2 (Wu and Li
! 2017) is incompatible with consolidation; must use poro_option=1 (constant -
! mustang_porosity derives it from the remaining composition for a partially
! eroded persisting mixture, so it naturally tracks consolidation) or
! poro_option=3 (ideal coarse/fine packing mix) instead
      IF (l_consolid .AND. poro_option .EQ. 2) THEN
         MPI_master_only WRITE (ierrorlog, *) '****************************'
         MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
         MPI_master_only WRITE (ierrorlog, *) ' You are taking into account CONSOLIDATION PROCESS'
         MPI_master_only WRITE (ierrorlog, *) ' with poro_option = ', poro_option
         MPI_master_only WRITE (ierrorlog, *) ' this combination is not allowed.'
         MPI_master_only WRITE (ierrorlog, *) ' Please choose poro_option = 1 or 3 in the namelist.'
         MPI_master_only WRITE (ierrorlog, *)
         STOP 1
      END IF

! test poro_option=2 (Wu and Li 2017) needs a meaningful grain diameter for
! every mud class
      IF (poro_option .EQ. 2) THEN
         DO isubs = imud1, imud2
            IF (diam_sed(isubs) .LE. epsilon_mustang) THEN
               MPI_master_only WRITE (ierrorlog, *) '****************************'
               MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
               MPI_master_only WRITE (ierrorlog, *) ' You have chosen poro_option = 2 (Wu and Li 2017)'
               MPI_master_only WRITE (ierrorlog, *) ' This formula needs a meaningful (non-zero) grain'
               MPI_master_only WRITE (ierrorlog, *) ' diameter for every mud class.'
               MPI_master_only WRITE (ierrorlog, *) ' but mud variable ', name_var(isubs)
               MPI_master_only WRITE (ierrorlog, *) ' has diam_n = ', diam_sed(isubs)
               MPI_master_only WRITE (ierrorlog, *) ' Please set diam_n for this variable in the substance'
               MPI_master_only WRITE (ierrorlog, *) ' namelist, or choose poro_option = 1 or 3 instead.'
               MPI_master_only WRITE (ierrorlog, *)
               STOP 1
            END IF
         END DO
      END IF

! test flocmod needs a meaningful grain diameter for every mud class :
! flocmod_init divides by diam_sed for every mud class (see the f_rho
! computation in flocmod.F90), and diam_n defaults to 0 if left unset in the
! substance namelist
      IF (l_flocmod) THEN
         DO isubs = imud1, imud2
            IF (diam_sed(isubs) .LE. epsilon_mustang) THEN
               MPI_master_only WRITE (ierrorlog, *) '****************************'
               MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
               MPI_master_only WRITE (ierrorlog, *) ' You have chosen l_flocmod = .true.'
               MPI_master_only WRITE (ierrorlog, *) ' This module needs a meaningful (non-zero) grain'
               MPI_master_only WRITE (ierrorlog, *) ' diameter for every mud class.'
               MPI_master_only WRITE (ierrorlog, *) ' but mud variable ', name_var(isubs)
               MPI_master_only WRITE (ierrorlog, *) ' has diam_n = ', diam_sed(isubs)
               MPI_master_only WRITE (ierrorlog, *) ' Please set diam_n for this variable in the substance'
               MPI_master_only WRITE (ierrorlog, *) ' namelist.'
               MPI_master_only WRITE (ierrorlog, *)
               STOP 1
            END IF
         END DO
      END IF

! test erosion-by-class/poro_option compatibility : poro_option=1 (constant)
! has no composition dependence, so it cannot reflect how the mixture's
! packing changes when classes are eroded unevenly (different amounts/rates
! per class). poro_option=2 (Wu and Li 2017) and poro_option=3 (ideal
! coarse/fine packing mix) are both recomputed from the remaining composition
! and are fine.
      IF (l_erosion_by_class .AND. poro_option .EQ. 1) THEN
         MPI_master_only WRITE (ierrorlog, *) '****************************'
         MPI_master_only WRITE (ierrorlog, *) ' FATAL ERROR'
         MPI_master_only WRITE (ierrorlog, *) ' You have chosen l_erosion_by_class = .true.'
         MPI_master_only WRITE (ierrorlog, *) ' with poro_option = 1 (constant porosity)'
         MPI_master_only WRITE (ierrorlog, *) ' poro_option = 1 cannot reflect how the mixture packing'
         MPI_master_only WRITE (ierrorlog, *) ' changes as classes erode unevenly: this combination is'
         MPI_master_only WRITE (ierrorlog, *) ' not allowed.'
         MPI_master_only WRITE (ierrorlog, *) ' Please choose poro_option = 2 or 3 in the namelist.'
         MPI_master_only WRITE (ierrorlog, *)
         STOP 1
      END IF

! test bedload/erosion-by-class compatibility : bedload transport is only
! ever computed from the per-class erosion path (l_erosion_by_class=.true.);
! if some substance activates bedload in parasubstance.txt (l_bedload=.true.,
! derived from ibedload1/ibedload2) but l_erosion_by_class is left .false.,
! bedload fluxes would silently never be computed
      IF (l_bedload .AND. .NOT. l_erosion_by_class) THEN
         MPI_master_only WRITE (iwarnlog, *) '****************************'
         MPI_master_only WRITE (iwarnlog, *) ' WARNING    '
         MPI_master_only WRITE (iwarnlog, *) ' You have activated BEDLOAD TRANSPORT for at least'
         MPI_master_only WRITE (iwarnlog, *) ' one substance in parasubstance.txt, but l_erosion_by_class=.false.'
         MPI_master_only WRITE (iwarnlog, *) ' bedload fluxes are only computed in the per-class erosion path.'
         MPI_master_only WRITE (iwarnlog, *) ' l_bedload has been forced to .false. (no bedload transport).'
         MPI_master_only WRITE (iwarnlog, *) ' set l_erosion_by_class=.true. in namsedim_erosion if you want bedload'
         MPI_master_only WRITE (iwarnlog, *)
         l_bedload = .FALSE.
      END IF

   END SUBROUTINE mustang_compatibility
!!===========================================================================

   SUBROUTINE mustang_init_param()
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_init_param  ***
      !&E
      !&E ** Purpose : initialize MUSTANG parameters
      !&E
      !&E ** Description :
      !&E    - compute for each sand and gravel (for 1 to isand2)
      !&E       * diamstar
      !&E       * ws_sand
      !&E       * tetacri0
      !&E       * stresscri0
      !&E       * psi_sed (in V2)
      !&E    - compute for each sand (for isand1 to isand2)
      !&E       * E0_sand (in V2)
      !&E    - compute for each gravel, dans and mud (for 1 to imud2)
      !&E       * rosmrowsros
      !&E    - ros_sand_homogen = ros(isand1) if there is sand (isand1 > 0)
      !&E
      !&E ** Note : g and rho0 must be known
      !&E
      !&E ** Called by :  mustang_init
      !&E
      !&E--------------------------------------------------------------------------
      USE tools_calendar, ONLY: tool_datosec

    !! * Local declarations
      INTEGER        :: iv
      REAL(KIND=rlg) :: dtsedc, dtsedd, dtsedb  ! to compute consolidation subdt_consol
      REAL(KIND=rsh), PARAMETER :: shield_cri_wu = 0.03_rsh

    !!--------------------------------------------------------------------------
    !! * Executable part

      tstart_dyninsed = max(tool_datosec(date_start_dyninsed), time)
      t_dyninsed = tstart_dyninsed
      tstart_morpho = tool_datosec(date_start_morpho)
      dtsedc = 365._rlg*86400._rlg
      MPI_master_only write (*, *) 'init dtsedc = ', dtsedc
      dtsedd = dtsedc
      dtsedb = dtsedc
      IF (l_consolid) THEN
         dtsedc = dt_consolid
         MPI_master_only write (*, *) 'init dt_consolid = ', dt_consolid
      ELSE
         dt_consolid = dtsedc
         MPI_master_only write (*, *) 'init dt_consolid = ', dt_consolid
      END IF
      IF (l_diffused) THEN
         dtsedd = dt_diffused
      ELSE
         dt_diffused = dtsedd
      END IF
      IF (l_bioturb .OR. l_biodiffs) THEN
         dtsedb = dt_bioturb
      ELSE
         dt_bioturb = dtsedb
      END IF
      dt_dyninsed = MIN(dtsedc, dtsedd, dtsedb)
      dtsedc = 365._rlg*86400._rlg
      dtsedb = dtsedc
      IF (l_consolid) THEN
         dtsedc = subdt_consol
      ELSE
         subdt_consol = dtsedc
      END IF
      IF (l_bioturb) THEN
         dtsedb = subdt_bioturb
      ELSE
         subdt_bioturb = dtsedb
      END IF
      subdt_consol = MIN(dtsedb, dtsedc, dt_dyninsed)
      IF (l_morphocoupl) THEN
         t_morpho = tstart_morpho
         IF (l_MF_dhsed) THEN
            MF_dhsed = MF
            MF = 1._rsh
         ELSE
            MF_dhsed = 0._rsh  ! unused
            ! MF used, read from namelist
         END IF
      ELSE
         MF = 1.0_rsh
      END IF
      cexcs = 1.0_rsh - fexcs
      fws2 = fricwav*0.5_rsh
      l_dyn_insed = .FALSE.
      IF (l_consolid .OR. l_bioturb .OR. l_diffused .OR. l_biodiffs) l_dyn_insed = .TRUE.

      ! conversion of thickness reading in mm to m for computation
      epmax_nivsed_out = epmax_nivsed_out/1000.0_rsh
      ep_nivsed_out(:) = ep_nivsed_out(:)/1000.0_rsh
      IF (choice_nivsed_out == 1) nk_nivsed_out = ksdmax

      MPI_master_only write (*, *) 'mustang_init_param dt_consolid=', dt_consolid

      DO iv = 1, isand2

         ! here, for simplification, water density = rho0
         ! here, for simplification, viscosity = 1.e-6 constant
         ! 10000 = (1/viscosite**2)**(1/3)
         rosmrowsros(iv) = (ros(iv) - rho0)/ros(iv)
         diamstar(iv) = diam_sed(iv)*10000.0_rsh*(g*(ros(iv)/rho0 - 1.0_rsh))**0.33_rsh
         ! according to Soulsby, 1997, and if viscosity = 10-6 m/s :
         ws_sand(iv) = .000001_rsh*((107.33_rsh + 1.049_rsh*diamstar(iv)**3)**0.5_rsh - 10.36_rsh)/diam_sed(iv)

         ! Critical shear stress in erosion law (N/m2)
         IF (tau_cri_option == 0) THEN
            tetacri0(iv) = 0.3_rsh/(1.0_rsh + 1.2_rsh*diamstar(iv)) + 0.055_rsh*(1.0_rsh - EXP(-0.02_rsh*diamstar(iv)))
            stresscri0(iv) = tetacri0(iv)*g*(ros(iv) - rho0)*diam_sed(iv)
         ELSE IF (tau_cri_option == 1) THEN ! Wu and Lin (2014)
            stresscri0(iv) = g*(ros(iv) - rho0)*diam_sed(iv)*shield_cri_wu
         END IF

         psi_sed(iv) = LOG(diam_sed(iv)*1000.0_rsh)/LOG(2.0_rsh)
         IF (iv .ge. isand1) THEN
            E0_sand(iv) = mustang_E0sand(diam_sed(iv), stresscri0(iv), ros(iv), ws_sand(iv))
         END IF
      END DO ! iv = 1, isand2

      DO iv = imud1, imud2
         rosmrowsros(iv) = (ros(iv) - rho0)/ros(iv)
      END DO

      ! homogeneous sand density
      IF (nv_sand > 0) THEN
         iv = isand1
         ros_sand_homogen = ros(iv)
      END IF

   END SUBROUTINE mustang_init_param
!!=============================================================================
   SUBROUTINE mustang_init_fromfile

      !&E-------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_init_fromfile  ***
      !&E
      !&E ** Purpose : manages the fields to be re-initialized in case of the
      !&E              continuation of a previous run
      !&E
      !&E ** Description : open and read a netcdf file, written during a previous run
      !&E
      !&E ** Called by :  mustang_init
      !&E
      !&E-------------------------------------------------------------------------
    !! * Modules used
      USE mustang_dredging, ONLY: l_dredging, dredg_hsed_init

      implicit none

# include "netcdf.inc"
      real time_scale
      integer iv, k, itrc, indWrk
      integer ncid, indx, varid, ierr, lstr, lvar, latt, lenstr, &
         start(2), count(2), ibuff(6), nf_fread, checkdims
      character units*180, nomcv*30
      character inised_name*180
      real tmp(GLOBAL_2D_ARRAY)
      real tmp3d(GLOBAL_2D_ARRAY, ksdmin:ksdmax)

      tmp(GLOBAL_2D_ARRAY) = 0
      tmp3d(GLOBAL_2D_ARRAY, ksdmin:ksdmax) = 0
      z0sed(GLOBAL_2D_ARRAY) = z0seduni
      dzsmax(GLOBAL_2D_ARRAY) = dzsmaxuni
      ksmi(GLOBAL_2D_ARRAY) = ksmiuni
      ksma(GLOBAL_2D_ARRAY) = 0
      hsed(GLOBAL_2D_ARRAY) = 0.0_rsh
      dzs(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      cv_sed(-1:nv_tot, ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      c_sedtot(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      !
      ! Open initial conditions netCDF file for reading. Check that all
      ! spatial dimensions in that file are consistent with the model
      ! arrays, determine how many time records are available in the file
      ! and set record from which the dada will be read.
      !
      ! The record is set as follows: if only one time record is
      ! available in the file, then that record is used; otherwise
      ! THE LAST available record is used.

      !      if (may_day_flag.ne.0) return      !-->  EXIT
      inised_name = filrepsed
      lstr = lenstr(inised_name)
      ierr = nf_open(inised_name(1:lstr), nf_nowrite, ncid)
      if (ierr .eq. nf_noerr) then
         ierr = checkdims(ncid, inised_name, lstr, indx)

         if (ierr .ne. nf_noerr) then
            may_day_flag = 2
            return
         elseif (indx .eq. 0) then
            indx = 1
         end if
      else
         write (stdout, '(/1x,2A/15x,3A)') &
            'mustang_init_fromfile ERROR: Cannot ', &
            'open netCDF file', '''', inised_name(1:lstr), '''.'
         may_day_flag = 2                                    !--> ERROR
         return
      end if

      ! ksmi, ksma
      ierr = nf_inq_varid(ncid, 'ksmi', varid)
      if (ierr .eq. nf_noerr) then
         ierr = nf_fread(tmp, ncid, varid, indx, 0)
         ksmi(GLOBAL_2D_ARRAY) = INT(tmp(GLOBAL_2D_ARRAY))
         if (ierr .ne. nf_noerr) then
            MPI_master_only write (stdout, 2) 'ksmi', indx, inised_name(1:lstr)
            may_day_flag = 2                                  !--> ERROR
            return
         end if
      else
         MPI_master_only write (stdout, 1) 'ksmi', inised_name(1:lstr)
         may_day_flag = 2                                    !--> ERROR
         return
      end if

      ierr = nf_inq_varid(ncid, 'ksma', varid)
      if (ierr .eq. nf_noerr) then
         ierr = nf_fread(tmp, ncid, varid, indx, 0)
         ksma(GLOBAL_2D_ARRAY) = INT(tmp(GLOBAL_2D_ARRAY))

         if (ierr .ne. nf_noerr) then
            MPI_master_only write (stdout, 2) 'ksma', indx, inised_name(1:lstr)
            may_day_flag = 2                                  !--> ERROR
            return
         end if
      else
         MPI_master_only write (stdout, 1) 'ksma', inised_name(1:lstr)
         may_day_flag = 2                                    !--> ERROR
         return
      end if

! scheduling time for dynamic-in-sediment (consolidation/diffusion/
! bioturbation): restore it exactly
      ierr = nf_inq_varid(ncid, 't_dyninsed', varid)
      if (ierr .eq. nf_noerr) then
         ierr = nf_get_var1_FTYPE(ncid, varid, indx, t_dyninsed)
         if (ierr .ne. nf_noerr) then
            MPI_master_only write (stdout, 2) 't_dyninsed', indx, inised_name(1:lstr)
            may_day_flag = 2                                  !--> ERROR
            return
         end if
      end if

      WHERE (ksmi(GLOBAL_2D_ARRAY) < ksdmin)
         ksmi(GLOBAL_2D_ARRAY) = 1
         ksma(GLOBAL_2D_ARRAY) = 0
      END WHERE
      !  DZS
      ierr = nf_inq_varid(ncid, 'DZS', varid)
      if (ierr .eq. nf_noerr) then
         ierr = nf_fread(tmp3d, ncid, varid, indx, 24)
         do k = ksdmin, ksdmax
            dzs(k, :, :) = tmp3d(:, :, k)
            WHERE (dzs(k, GLOBAL_2D_ARRAY) == -valmanq) dzs(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         end do

         if (ierr .ne. nf_noerr) then
            MPI_master_only write (stdout, 2) 'DZS', indx, inised_name(1:lstr)
            may_day_flag = 2                                  !--> ERROR
            return
         end if
      else
         MPI_master_only write (stdout, 1) 'DZS', inised_name(1:lstr)
         may_day_flag = 2                                    !--> ERROR
         return
      end if

      ! CVSED

      c_sedtot(:, :, :) = 0.0_rsh
      do iv = -1, nv_adv ! no fix substance in sed

         if (iv == -1) then
            nomcv = 'temp_sed'
         elseif (iv == 0) then
            nomcv = 'salt_sed'
         else
            nomcv = TRIM(name_var(iv))//'_sed'
         end if

         ierr = nf_inq_varid(ncid, nomcv, varid)
         if (ierr .eq. nf_noerr) then
            ierr = nf_fread(tmp3d, ncid, varid, indx, 24)

            do k = ksdmin, ksdmax
               cv_sed(iv, k, :, :) = tmp3d(:, :, k)
               WHERE (cv_sed(iv, k, GLOBAL_2D_ARRAY) == -valmanq) &
                  cv_sed(iv, k, GLOBAL_2D_ARRAY) = 0.0_rsh
               c_sedtot(k, :, :) = c_sedtot(k, :, :) + cv_sed(iv, k, :, :)*typart(iv)
            end do

            if (ierr .ne. nf_noerr) then
               MPI_master_only write (stdout, 2) nomcv, indx, inised_name(1:lstr)
               may_day_flag = 2                                  !--> ERROR
               return
            end if

         else
            if (iv > nvpc .and. iv < nvp + 1) then
               ! not constitutive particulate  variables (Initial in M/Msed converted to M/m3 sed)
               IF (irkm_var_assoc(iv) > 0) THEN
                  do k = ksdmin, ksdmax
                     cv_sed(iv, k, :, :) = cini_sed(iv)*cv_sed(irkm_var_assoc(iv), k, :, :)
                  end do
               ELSE
                  do k = ksdmin, ksdmax
                     cv_sed(iv, k, :, :) = cini_sed(iv)*c_sedtot(k, :, :)
                  end do
               END IF
               MPI_master_only write (stdout, 3) nomcv, inised_name(1:lstr)
            else if (iv > nvp) then
               ! dissolved variables (M/m3 EI)
               do k = ksdmin, ksdmax
                  cv_sed(iv, k, :, :) = cini_sed(iv)
               end do
               MPI_master_only write (stdout, 3) nomcv, name_var(iv), &
                  inised_name(1:lstr)
            else
               MPI_master_only write (stdout, 1) nomcv, inised_name(1:lstr)
               may_day_flag = 2                   !--> ERROR
               return
            end if
         end if
      end do

      do k = ksdmin, ksdmax
         WHERE (c_sedtot(k, GLOBAL_2D_ARRAY) == -valmanq) c_sedtot(k, GLOBAL_2D_ARRAY) = 0.0_rsh
      end do

! land cells
#ifdef MASKING
      do k = ksdmin, ksdmax
         WHERE (rmask(GLOBAL_2D_ARRAY) == 0.0_rsh) c_sedtot(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         WHERE (rmask(GLOBAL_2D_ARRAY) == 0.0_rsh) dzs(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         WHERE (rmask(GLOBAL_2D_ARRAY) == 0.0_rsh) poro(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         do iv = -1, nv_tot
            WHERE (rmask(GLOBAL_2D_ARRAY) == 0.0_rsh) cv_sed(iv, k, GLOBAL_2D_ARRAY) = 0.0_rsh
         end do
      end do
      WHERE (rmask(GLOBAL_2D_ARRAY) == 0.0_rsh) ksma(GLOBAL_2D_ARRAY) = 0
#endif

      ! dredging
      if (l_dredging) then
         ierr = nf_inq_varid(ncid, 'dredg_hsed_init', varid)
         if (ierr .eq. nf_noerr) then
            ierr = nf_fread(tmp, ncid, varid, indx, 0)
            dredg_hsed_init(GLOBAL_2D_ARRAY) = tmp(GLOBAL_2D_ARRAY)
            if (ierr .ne. nf_noerr) then
               MPI_master_only write (stdout, 2) 'dredg_hsed_init', indx, inised_name(1:lstr)
               may_day_flag = 2                                  !--> ERROR
               return
            end if
         else
            MPI_master_only write (stdout, 1) 'dredg_hsed_init', inised_name(1:lstr)
            may_day_flag = 2                                    !--> ERROR
            return
         end if
      end if

      ! Close input NetCDF file.
      !
      ierr = nf_close(ncid)

1     format(/1x, 'mustang_init_fromfile - unable to find variable:', 1x, A, &
              /15x, 'in input NetCDF file:', 1x, A/)
2     format(/1x, 'mustang_init_fromfile - error while reading variable:', 1x, A, &
              2x, 'at time record =', i4/15x, 'in input NetCDF file:', 1x, A/)
3     format(/1x, 'mustang_init_fromfile - unable to find variable:', 1x, A, /10x, A, &
                         &                            /15x, 'in input NetCDF file:', 1x, A, &
                             1x, '-> analytical value (cini_sed)'/)
      return

   END SUBROUTINE mustang_init_fromfile

!!===========================================================================================

   SUBROUTINE mustang_sedinit(ifirst, ilast, jfirst, jlast, h)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_sedinit  ***
      !&E
      !&E ** Purpose : initialize the sediment geometry & content
      !&E
      !&E ** Description :
      !&E
      !&E ** Called by :  mustang_init_sediment only if l_unised
      !&E
      !&E--------------------------------------------------------------------------
      USE mustang_dredging, ONLY: l_dredging, dredg_hsed_init

      implicit none

    !! * Arguments
      INTEGER, INTENT(IN)                                        :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)       :: h

    !! * Local declarations
      CHARACTER*50   :: filesand, filemud
      INTEGER        :: i, j, k, iv, ivg, imud_nobio, IERR_MPI
      REAL(KIND=rsh) :: dzsf, dzsgrv, dzssan, dzsmud, voldepgrv, voldepsan, masdepmud, h0max_def, &
                        dvolsan, dmasmud, dmasmudgrav, dmasmudsand, cini_modif, tot_csed_init, dzsmaxmin

    !! * Executable part

      dzsmax(GLOBAL_2D_ARRAY) = dzsmaxuni
      z0sed(GLOBAL_2D_ARRAY) = z0seduni
      ksmi(GLOBAL_2D_ARRAY) = ksmiuni
      ksma(GLOBAL_2D_ARRAY) = 0
      hsed(GLOBAL_2D_ARRAY) = -valmanq
      dzs(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = -valmanq
      cv_sed(-1:nv_tot, ksdmin:ksdmax, GLOBAL_2D_ARRAY) = -valmanq
      c_sedtot(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = -valmanq

      ! uniform bed :
      WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) ksmi(GLOBAL_2D_ARRAY) = ksmiuni
      WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) ksma(GLOBAL_2D_ARRAY) = ksmauni
      DO k = ksdmin, ksdmax
         WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) dzs(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) c_sedtot(k, GLOBAL_2D_ARRAY) = 0.0_rsh
         DO iv = -1, nv_tot
            WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) cv_sed(iv, k, GLOBAL_2D_ARRAY) = 0.0_rsh
         END DO
      END DO

      ! if biological variable (detrital organic matter) are constitutive particulaite variable
      !     readjustment of cini_sed (fraction of csedtot : somme=1)
      cini_modif = 0.0_rsh
      imud_nobio = 1
      DO iv = 1, isand2
         cini_modif = cini_modif + cini_sed(iv)
      END DO
      DO iv = imud1, imud2
         IF (unit_modif_mudbio_N2dw(irk_fil(iv)) .NE. 1.0_rsh) THEN
            ! variable bio (Ndet) mis en constitutive mais exprime dans la donnee initiale en mmole/kg de sediment total
            !cini_sed(iv)=cini_sed(iv)/cseduni
            cini_modif = cini_modif + cini_sed(iv)
         ELSE
            ! vase non detritique
            IF (cini_sed(iv) > (1.0_rsh - cini_modif)) imud_nobio = iv
            cini_modif = cini_modif + cini_sed(iv)
         END IF
      END DO
      IF (cini_modif > 1.0_rsh) cini_sed(imud_nobio) = cini_sed(imud_nobio) - cini_modif + 1.0_rsh

      tot_csed_init = 0.0_rsh
      DO iv = 1, nvpc
         ! constitutive variables : cini_sed in fraction of cseduni
         tot_csed_init = tot_csed_init + cini_sed(iv)
      END DO

      IF (nvpc > 0 .AND. abs(tot_csed_init - 1.0_rsh) > epsilon_MUSTANG) THEN
         MPI_master_only WRITE (ierrorlog, *) ' '
         MPI_master_only WRITE (ierrorlog, *) ' inital concentrations of constitutive particulate matter'
         MPI_master_only WRITE (ierrorlog, *) ' have not been well defined'
         MPI_master_only WRITE (ierrorlog, *) ' See variable.dat to give fraction of total concentration '
         MPI_master_only WRITE (ierrorlog, *) ' for each constitutive variable (GRAV, SAND, MUD) (but not MUDB) '
         MPI_master_only WRITE (ierrorlog, *) ' : the sum of all must be =1 and it is :'
         MPI_master_only WRITE (ierrorlog, *) tot_csed_init
         MPI_master_only WRITE (ierrorlog, *) ' difference with 1 is :'
         MPI_master_only WRITE (ierrorlog, *) abs(tot_csed_init - 1.0_rsh)
         STOP 1
      ELSE
         DO iv = 1, nvpc
            ! force fraction sum to equal 1.
            cini_sed(iv) = cini_sed(iv)/tot_csed_init
         END DO
      END IF

      WHERE (h(GLOBAL_2D_ARRAY) /= -valmanq) hsed(GLOBAL_2D_ARRAY) = hseduni

      DO j = jfirst, jlast
      DO i = ifirst, ilast
         IF (h(i, j) /= -valmanq) THEN
#ifdef MASKING
            IF (rmask(i, j) == 1.0_rsh) THEN
#endif
               DO k = ksmi(i, j), ksma(i, j)
                  c_sedtot(k, i, j) = 0.0_rsh
                  DO iv = 1, nvpc
                     ! constitutive variables : cini_sed in % of cseduni
                     cv_sed(iv, k, i, j) = cseduni*cini_sed(iv)
                     c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                  END DO
                  ! porosity estimation moved after dzs evaluation below
                  DO iv = nvpc + 1, nvp
                     ! non constitutive variables : cini_sed in conc/kg of sediment
                     IF (irkm_var_assoc(iv) > 0) THEN
                        cv_sed(iv, k, i, j) = cini_sed(iv)*cv_sed(irkm_var_assoc(iv), k, i, j)
                     ELSE
                        cv_sed(iv, k, i, j) = cini_sed(iv)*c_sedtot(k, i, j)
                     END IF
                  END DO
                  IF (l_initsed_vardiss) THEN
                     ! initalisation avec cv_wat (CW) du fond
                     DO iv = nvp + 1, nv_adv
                        ! dissolved variables : cini_sed in conc/m3 of pore water
                        cv_sed(iv, k, i, j) = cw_bottom_MUSTANG(iv, i, j)
                     END DO
                  ELSE
                     ! initalisation avec cini (variable.dat)
                     DO iv = nvp + 1, nv_adv
                        ! dissolved variables : cini_sed in conc/m3 of pore water
                        cv_sed(iv, k, i, j) = cini_sed(iv)
                     END DO
                  END IF
                  DO iv = nv_adv + 1, nv_state
                     ! + fixed variables : cini_sed in conc/m3 of sediment
                     cv_sed(iv, k, i, j) = cini_sed(iv)
                  END DO
                  IF (l_initsed_vardiss) THEN
                     ! initalisation avec valeurs du fond
                     cv_sed(-1, k, i, j) = temp_bottom_MUSTANG(i, j)
                     cv_sed(0, k, i, j) = sal_bottom_MUSTANG(i, j)
                  ELSE
                     cv_sed(-1, k, i, j) = tini_sed
                     cv_sed(0, k, i, j) = sini_sed
                  END IF
               END DO
            ELSE
               ! land cell (or invalid depth): no sediment bed here,
               ! keep cv_sed/c_sedtot at zero instead of leaving
               ! whatever uniform value a previous pass left behind
               c_sedtot(ksdmin:ksdmax, i, j) = 0.0_rsh
               cv_sed(:, ksdmin:ksdmax, i, j) = 0.0_rsh
            END IF
#ifdef MASKING
         END IF
#endif
      END DO
      END DO

!   regular vertical mesh
!   ---------------------

      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (ksma(i, j) .NE. 0) THEN
               dzsf = hsed(i, j)/float(ksma(i, j) - ksmi(i, j) + 1)
               DO k = ksmi(i, j), ksma(i, j)
                  dzs(k, i, j) = dzsf
               END DO
            ELSE
               dzs(:, i, j) = 0.0_rsh
               hsed(i, j) = 0.0_rsh
            END IF
         END DO
      END DO

      IF (l_dredging) THEN
         dredg_hsed_init(GLOBAL_2D_ARRAY) = hsed(GLOBAL_2D_ARRAY)
      END IF

! DZSmax non uniform
      IF (.NOT. l_dzsmaxuni) THEN
         IF (dzsmaxuni == 0.0_rsh) THEN
            MPI_master_only write (ierrorlog, *) ' ERROR in paraMUSTANG : dzsmaxuni =0. and l_unised=.TRUE.'
            MPI_master_only write (ierrorlog, *) ' if dzsmaxuni =0. dzsmax must be read in an initial file '
            MPI_master_only write (ierrorlog, *) '  dzsmax must be evaluated from dzsmaxuni not null'
            STOP 1
         END IF

         ! definition of dzsmax
         ! estimated as a function of depth and dzsmaxuni considered as the max value of dzsmax
         ! here minimum value of dzsmax in depth = dzsmaxuni / 100
         ! max depth giving the lowest value of dzsma to inform, setting by default = 50m
         dzsmaxmin = dzsmaxuni/100._rsh
         h0max_def = 50.0_rsh
         MPI_master_only write (iscreenlog, *)
         MPI_master_only write (iscreenlog, *) 'DZSMAX NON UNIFORM'
         MPI_master_only write (iscreenlog, *) &
            'by default linearly computed in mustang_sedinit '
         MPI_master_only write (iscreenlog, *) &
            'from dzsmaxuni (', dzsmaxuni, 'm) to dzsmaxuni/100 (', dzsmaxmin, 'm) depending on water depth'
         MPI_master_only write (iscreenlog, *) &
            'dzsmax minimum for depth > ', h0max_def
         MPI_master_only write (iscreenlog, *) &
            'PROGRAM your own initialization of dzsmax (or READ a file) in mustang_sedinit'
         dzsmax(GLOBAL_2D_ARRAY) = (h0max_def - h(GLOBAL_2D_ARRAY))/h0max_def*dzsmaxuni + dzsmaxmin
         WHERE (dzsmax(GLOBAL_2D_ARRAY) > dzsmaxuni) dzsmax(GLOBAL_2D_ARRAY) = dzsmaxuni
         WHERE (dzsmax(GLOBAL_2D_ARRAY) < dzsmaxmin) dzsmax(GLOBAL_2D_ARRAY) = dzsmaxmin

         ! or to be read in a data file (to be programmed)

      END IF

   END SUBROUTINE mustang_sedinit

!!===========================================================================

   SUBROUTINE mustang_check_output_param
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_check_output_param  ***
      !&E
      !&E ** Purpose : check input options and input parameters compatibilities
      !&E--------------------------------------------------------------------------
        !! * Local declarations
      INTEGER        :: k, err, nk_nivsed_outlu
      REAL(KIND=rsh) :: dzs_estim

      nk_nivsed_outlu = nk_nivsed_out
      IF (choice_nivsed_out == 1) THEN
         MPI_master_only WRITE (iscreenlog, *) 'results in sediment will be save on all the sediment layers (ksdmax)'
         nk_nivsed_out = ksdmax
      ELSE IF (choice_nivsed_out == 2) THEN
         IF (nk_nivsed_outlu > ksdmax) THEN
            nk_nivsed_out = ksdmax
         ELSE IF (nk_nivsed_outlu < 1) THEN
            MPI_master_only WRITE (iscreenlog, *) &
               'Wrong nk_nivsed_out value, should be between 1 and', ksdmax
            STOP 1
         END IF
         MPI_master_only WRITE (iscreenlog, *) &
            'results in sediment will be save only for the first ', nk_nivsed_out, &
            ' layers from sediment surface, one average for the last'
      ELSE IF (choice_nivsed_out == 3) THEN
         dzs_estim = MIN(dzsmaxuni, hseduni/ksmauni)
         nk_nivsed_out = MIN(ksdmax, INT(epmax_nivsed_out/dzs_estim) + 3)
         MPI_master_only WRITE (iscreenlog, *) &
            'results in sediment will be save from sediment surface till ', &
            epmax_nivsed_out*1000, 'mmeters (integration below)'
         MPI_master_only WRITE (iscreenlog, *) &
            'the last layer saved in the sediment output file will be that  ', &
            'the bottom of which exceeds the desired maximum thickness '
         IF (.NOT. l_dzsmaxuni) THEN
            MPI_master_only WRITE (iscreenlog, *)
            MPI_master_only WRITE (iscreenlog, *) &
    '            if dzsmax is not uniform, it could be smaller than dzsmaxuni and  &
&                            then there may be points where '
            MPI_master_only WRITE (iscreenlog, *) &
               '             this number is not sufficient to describe the maximum thickness'
            MPI_master_only WRITE (iscreenlog, *)
            MPI_master_only WRITE (iscreenlog, *) &
               'This option is not recommended with l_dzsmaxuni=.False.'
         END IF

      ELSE IF (choice_nivsed_out == 4) THEN
         IF (nk_nivsed_outlu > min(5, ksdmax - 1)) THEN
            MPI_master_only WRITE (iscreenlog, *) 'ERROR in namelist namsedoutput (paraMUSTANG.txt) '
            MPI_master_only WRITE (iscreenlog, *) 'nk_nivsed_out must be <=min(5,', ksdmax - 1, ')'
            MPI_master_only WRITE (iscreenlog, *) 'nk_nivsed_out = ', nk_nivsed_outlu, ' is not allowed.'
            MPI_master_only WRITE (iscreenlog, *) &
               'Please choose nk_nivsed_out <=min(5,', ksdmax - 1, ') in the namelist.'
            STOP 1
         ELSE IF (nk_nivsed_outlu < 1) THEN
            MPI_master_only WRITE (iscreenlog, *) &
               'Wrong nk_nivsed_out value, should be between 1 and min(5,', ksdmax - 1, ')'
            STOP 1
         END IF
         err = 0
         DO k = 1, nk_nivsed_outlu
            IF (ep_nivsed_out(k) == 0.) THEN
               MPI_master_only WRITE (iscreenlog, *) &
                  'Wrong ep_nivsed_out(', k, ') value, should not be zero'
               err = err + 1
            END IF
         END DO
         IF (err > 0) THEN
            STOP 1
         END IF

         nk_nivsed_out = nk_nivsed_outlu + 1
         ALLOCATE (ep_nivsed_outp1(nk_nivsed_out))
         ep_nivsed_outp1(1:nk_nivsed_outlu) = ep_nivsed_out(1:nk_nivsed_outlu)
         ep_nivsed_outp1(nk_nivsed_out) = 10.0_rsh

         MPI_master_only WRITE (iscreenlog, *) &
            'results in sediment will be save on ', nk_nivsed_out - 1, &
            'integrated layers whom thickness are constant and given by user - first is  sediment surface'
         MPI_master_only WRITE (iscreenlog, *) &
            'the ', nk_nivsed_out, 'layer will be an integrated layer till the bottom'

      ELSE
         MPI_master_only WRITE (iscreenlog, *) &
            'Wrong choice_nivsed_out value, should be 1,2,3 or 4'
         STOP 1
      END IF !choice_nivsed_out

   END SUBROUTINE mustang_check_output_param

!!===========================================================================

   SUBROUTINE mustang_allocate_output_arrays
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_allocate_output_arrays  ***
      !&E
      !&E ** Purpose : prepare needed output arrays
      !&E--------------------------------------------------------------------------

#if defined BLOOM && defined key_BLOOM_insed
      USE comBIOLink, ONLY: ndiag_tot, ndiag_3d_sed, ndiag_2d_sed, ndiag_1d, ndiag_2d
      ALLOCATE (var2D_diagsed(GLOBAL_2D_ARRAY, ndiag_1d + ndiag_2d - ndiag_2d_sed + 1:ndiag_1d + ndiag_2d))
      ALLOCATE (var3D_diagsed(nk_nivsed_out, GLOBAL_2D_ARRAY, ndiag_tot - ndiag_3d_sed + 1:ndiag_tot))
#endif
      IF (l_outsed_hsed) THEN
         ALLOCATE (var2D_hsed(GLOBAL_2D_ARRAY))
         var2D_hsed(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_dzs) THEN
         ALLOCATE (var3D_dzs(nk_nivsed_out, GLOBAL_2D_ARRAY))
         var3D_dzs(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_poro) THEN
         ALLOCATE (var3D_poro(nk_nivsed_out, GLOBAL_2D_ARRAY))
         var3D_poro(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_temp_sed) THEN
         ALLOCATE (var3D_TEMP(nk_nivsed_out, GLOBAL_2D_ARRAY))
         var3D_TEMP(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_salt_sed) THEN
         ALLOCATE (var3D_SAL(nk_nivsed_out, GLOBAL_2D_ARRAY))
         var3D_SAL(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_cv_sed) THEN
         ALLOCATE (var3D_cvsed(nk_nivsed_out, GLOBAL_2D_ARRAY, ntrc_subs))
         var3D_cvsed(:, GLOBAL_2D_ARRAY, ntrc_subs) = 0.0_rsh
      END IF
      IF (l_outsed_toce) THEN
         ALLOCATE (var2D_toce(nvpc, GLOBAL_2D_ARRAY))
         var2D_toce(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_flx_s2w_w2s) THEN
         ALLOCATE (var2D_flx_s2w(nvpc, GLOBAL_2D_ARRAY))
         var2D_flx_s2w(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_flx_s2w_w2s) THEN
         ALLOCATE (var2D_flx_w2s(nvpc, GLOBAL_2D_ARRAY))
         var2D_flx_w2s(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF

      IF (l_outsed_frmudsup) THEN
         ALLOCATE (var2D_frmudsup(GLOBAL_2D_ARRAY))
         var2D_frmudsup(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_dzs_ksmax) THEN
         ALLOCATE (var2D_dzs_ksmax(GLOBAL_2D_ARRAY))
         var2D_dzs_ksmax(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_flx_s2w_w2s) THEN
         ALLOCATE (var2D_flx_s2w_coh(GLOBAL_2D_ARRAY))
         var2D_flx_s2w_coh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_w2s_coh(GLOBAL_2D_ARRAY))
         var2D_flx_w2s_coh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_s2w_noncoh(GLOBAL_2D_ARRAY))
         var2D_flx_s2w_noncoh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_w2s_noncoh(GLOBAL_2D_ARRAY))
         var2D_flx_w2s_noncoh(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF

      IF (l_outsed_pephm_fcor) THEN
         ALLOCATE (var2D_pephm_fcor(nvpc, GLOBAL_2D_ARRAY))
         var2D_pephm_fcor(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_theoric_active_layer) THEN
         ALLOCATE (var2D_theoric_active_layer(GLOBAL_2D_ARRAY))
         var2D_theoric_active_layer(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_outsed_ero_details) THEN
         ALLOCATE (var2D_tero_noncoh(GLOBAL_2D_ARRAY))
         var2D_tero_noncoh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_tero_coh(GLOBAL_2D_ARRAY))
         var2D_tero_coh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_pct_iter_noncoh(GLOBAL_2D_ARRAY))
         var2D_pct_iter_noncoh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_pct_iter_coh(GLOBAL_2D_ARRAY))
         var2D_pct_iter_coh(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_niter_ero(GLOBAL_2D_ARRAY))
         var2D_niter_ero(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_bedload .AND. l_outsed_bedload) THEN
         ALLOCATE (var2D_flx_bx(nvpc, GLOBAL_2D_ARRAY))
         var2D_flx_bx(:, GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_by(nvpc, GLOBAL_2D_ARRAY))
         var2D_flx_by(:, GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_bil_bedload(nvpc, GLOBAL_2D_ARRAY))
         var2D_bil_bedload(:, GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_bx_int(GLOBAL_2D_ARRAY))
         var2D_flx_bx_int(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_flx_by_int(GLOBAL_2D_ARRAY))
         var2D_flx_by_int(GLOBAL_2D_ARRAY) = 0.0_rsh
         ALLOCATE (var2D_bil_bedload_int(GLOBAL_2D_ARRAY))
         var2D_bil_bedload_int(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_bedload .AND. l_outsed_fsusp) THEN
         ALLOCATE (var2D_fsusp(nvpc, GLOBAL_2D_ARRAY))
         var2D_fsusp(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      IF (l_dyn_insed) THEN
         IF (l_outsed_consolidation) THEN
            IF (choice_nivsed_out == 1) then
               ALLOCATE (var3Dksed_loadograv(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_loadograv(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_permeab(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_permeab(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_sigmapsg(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_sigmapsg(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_dtsdzs(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_dtsdzs(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_hinder(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_hinder(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_sed_rate(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_sed_rate(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_sigmadjge(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_sigmadjge(:, GLOBAL_2D_ARRAY) = 0.0_rsh
               ALLOCATE (var3Dksed_stateconsol(nk_nivsed_out, GLOBAL_2D_ARRAY))
               var3Dksed_stateconsol(:, GLOBAL_2D_ARRAY) = 0.0_rsh
            ELSE
               l_outsed_consolidation = .FALSE. ! no output if not all sediment in output
            END IF
         END IF

      END IF

   END SUBROUTINE mustang_allocate_output_arrays

!!===========================================================================

   SUBROUTINE mustang_init_output
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_init_output  ***
      !&E
      !&E ** Purpose : check parameters and prepare needed arrays
      !&E--------------------------------------------------------------------------

      MPI_master_only WRITE (iscreenlog, *)
      MPI_master_only WRITE (iscreenlog, *) '***************************************************************'
      MPI_master_only WRITE (iscreenlog, *) '*****************     SEDIMENT INIT OUTPUT  *******************'
      MPI_master_only WRITE (iscreenlog, *) '***************************************************************'
      MPI_master_only WRITE (iscreenlog, *)

      CALL mustang_check_output_param

      CALL mustang_allocate_output_arrays

      CALL mustang_init_vname

      MPI_master_only WRITE (iscreenlog, *)
      MPI_master_only WRITE (iscreenlog, *) '***************************************************************'
      MPI_master_only WRITE (iscreenlog, *) '***************   SEDIMENT END INIT OUTPUT  *******************'
      MPI_master_only WRITE (iscreenlog, *) '***************************************************************'
      MPI_master_only WRITE (iscreenlog, *)

   END SUBROUTINE mustang_init_output
!!===========================================================================

   SUBROUTINE mustang_init_vname
      !!---------------------------------------------------------------------
      !!                 *** mustang_init_vname  ***
      !!
      !! ** Purpose : initialize MUSTANG output vname and variables
      !!
      !!---------------------------------------------------------------------
      USE mustang_dredging, ONLY: l_dredging

      IMPLICIT NONE

      INTEGER indx, isubs

      if (l_dredging) then
         rstMust_nbvar = NT + 4
      else
         rstMust_nbvar = NT + 3
      end if

      ALLOCATE (rstMust(1:rstMust_nbvar))
      ALLOCATE (rstoutintegerMust(1:rstMust_nbvar))
      ALLOCATE (rstout2DMust(1:rstMust_nbvar))
      ALLOCATE (rstout3DsedMust(1:rstMust_nbvar))
      ALLOCATE (vname_rstMust(20, 1:rstMust_nbvar))

      vname_rstMust(:, :) = ""
      rstoutintegerMust(:) = .FALSE.
      rstout2DMust(:) = .FALSE.
      rstout3DsedMust(:) = .FALSE.

      outMust_nbvar = 2*ntrc_subs + 3*nvpc + 17
      outMust_nbvar = outMust_nbvar + nvpc + 6
      outMust_nbvar = outMust_nbvar + 4*nvpc + 3
      if (l_dyn_insed) outMust_nbvar = outMust_nbvar + 8

      ALLOCATE (hisMust(1:outMust_nbvar))
      ALLOCATE (avgMust(1:outMust_nbvar))
      ALLOCATE (outMust(1:outMust_nbvar))
      ALLOCATE (out2DMust(1:outMust_nbvar))
      ALLOCATE (out3DsedMust(1:outMust_nbvar))
      ALLOCATE (vname_Must(20, 1:outMust_nbvar))

      vname_Must(:, :) = ""
      outMust(:) = .FALSE.
      out2DMust(:) = .FALSE.
      out3DsedMust(:) = .FALSE.

      ! RESTART file
      indx = 1
      vname_rstMust(1, indx) = 'ksmi'
      vname_rstMust(2, indx) = 'lower sediment layer index'
      vname_rstMust(3, indx) = 'no units'
      vname_rstMust(4, indx) = ' '
      vname_rstMust(5, indx) = ' '
      vname_rstMust(6, indx) = ' '
      vname_rstMust(7, indx) = ' '
      rstoutintegerMust(indx) = .TRUE.
      rstout2DMust(indx) = .FALSE.
      rstout3DsedMust(indx) = .FALSE.

      indx = 2
      vname_rstMust(1, indx) = 'ksma'
      vname_rstMust(2, indx) = 'upper sediment layer index'
      vname_rstMust(3, indx) = 'no units'
      vname_rstMust(4, indx) = ' '
      vname_rstMust(5, indx) = ' '
      vname_rstMust(6, indx) = ' '
      vname_rstMust(7, indx) = ' '
      rstoutintegerMust(indx) = .TRUE.
      rstout2DMust(indx) = .FALSE.
      rstout3DsedMust(indx) = .FALSE.

      indx = 3
      vname_rstMust(1, indx) = 'DZS'
      vname_rstMust(2, indx) = 'thickness of sediment layer'
      vname_rstMust(3, indx) = 'meter'
      vname_rstMust(4, indx) = ' '
      vname_rstMust(5, indx) = ' '
      vname_rstMust(6, indx) = ' '
      vname_rstMust(7, indx) = ' '
      rstoutintegerMust(indx) = .FALSE.
      rstout2DMust(indx) = .FALSE.
      rstout3DsedMust(indx) = .TRUE.

      indx = 4
      vname_rstMust(1, indx) = 'temp_sed'
      vname_rstMust(2, indx) = 'sediment temperature'
      vname_rstMust(3, indx) = 'Celsius'
      vname_rstMust(4, indx) = ' '
      vname_rstMust(5, indx) = ' '
      vname_rstMust(6, indx) = ' '
      vname_rstMust(7, indx) = ' '
      rstoutintegerMust(indx) = .FALSE.
      rstout2DMust(indx) = .FALSE.
      rstout3DsedMust(indx) = .TRUE.

      indx = 5
      vname_rstMust(1, indx) = 'salt_sed'
      vname_rstMust(2, indx) = 'sediment salinity'
      vname_rstMust(3, indx) = 'PSU'
      vname_rstMust(4, indx) = ' '
      vname_rstMust(5, indx) = ' '
      vname_rstMust(6, indx) = ' '
      vname_rstMust(7, indx) = ' '
      rstoutintegerMust(indx) = .FALSE.
      rstout2DMust(indx) = .FALSE.
      rstout3DsedMust(indx) = .TRUE.

      DO isubs = 1, ntrc_subs
         indx = indx + 1
         vname_rstMust(1, indx) = TRIM(name_var(isubs))//'_sed'
         vname_rstMust(2, indx) = TRIM(long_name_var(isubs))//'_sed'
         vname_rstMust(3, indx) = unit_var(isubs)
         vname_rstMust(4, indx) = TRIM(ADJUSTL(ADJUSTR(standard_name_var(isubs))))//', scalar, series'
         vname_rstMust(5, indx) = ' '
         vname_rstMust(6, indx) = ' '
         vname_rstMust(7, indx) = ' '
         rstoutintegerMust(indx) = .FALSE.
         rstout2DMust(indx) = .FALSE.
         rstout3DsedMust(indx) = .TRUE.
      END DO

      if (l_dredging) then
         indx = indx + 1
         vname_rstMust(1, indx) = 'dredg_hsed_init'
         vname_rstMust(2, indx) = 'initial sediment height'
         vname_rstMust(3, indx) = 'm'
         vname_rstMust(4, indx) = ' '
         vname_rstMust(5, indx) = ' '
         vname_rstMust(6, indx) = ' '
         vname_rstMust(7, indx) = ' '
         rstoutintegerMust(indx) = .FALSE.
         rstout2DMust(indx) = .TRUE.
         rstout3DsedMust(indx) = .FALSE.
      end if

      ! end for RESTART file

      ! HIS file

      indx = 1
      vname_Must(1, indx) = 'NB_LAY_SED'
      vname_Must(2, indx) = 'number of sediment layers'
      vname_Must(3, indx) = 'no units'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_nb_lay_sed) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'HSED'
      vname_Must(2, indx) = 'total thickness of sediment'
      vname_Must(3, indx) = 'meter'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_hsed) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'TAUSKIN'
      vname_Must(2, indx) = 'total bottom shear stress for erosion'
      vname_Must(3, indx) = 'N/m2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_tauskin) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'TAUSKIN_C'
      vname_Must(2, indx) = 'current bottom shear stress for erosion'
      vname_Must(3, indx) = 'N/m2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_tauskin_cw) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'TAUSKIN_W'
      vname_Must(2, indx) = 'wave bottom shear stress for erosion'
      vname_Must(3, indx) = 'N/m2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_tauskin_cw) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'DZS'
      vname_Must(2, indx) = 'thickness of sediment layer'
      vname_Must(3, indx) = 'meter'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_dzs) outMust(indx) = .TRUE.
      out2DMust(indx) = .FALSE.
      out3DsedMust(indx) = .TRUE.

      indx = indx + 1
      vname_Must(1, indx) = 'poro'
      vname_Must(2, indx) = 'porosity'
      vname_Must(3, indx) = 'no unit'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_poro) outMust(indx) = .TRUE.
      out2DMust(indx) = .FALSE.
      out3DsedMust(indx) = .TRUE.

      indx = indx + 1
      vname_Must(1, indx) = 'temp_sed'
      vname_Must(2, indx) = 'sediment temperature'
      vname_Must(3, indx) = 'Celsius'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_temp_sed) outMust(indx) = .TRUE.
      out2DMust(indx) = .FALSE.
      out3DsedMust(indx) = .TRUE.

      indx = indx + 1
      vname_Must(1, indx) = 'salt_sed'
      vname_Must(2, indx) = 'sediment salinity'
      vname_Must(3, indx) = 'PSU'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_salt_sed) outMust(indx) = .TRUE.
      out2DMust(indx) = .FALSE.
      out3DsedMust(indx) = .TRUE.

      DO isubs = 1, ntrc_subs
         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_sed'
         vname_Must(2, indx) = TRIM(long_name_var(isubs))//'_sed'
         vname_Must(3, indx) = unit_var(isubs)
#           if defined BLOOM && defined key_BLOOM_insed
         if (isubs .gt. nvpc .and. isubs .le. nvp) then
            vname_Must(3, indx) = "mmol/kgSed"
         end if
#           endif
         vname_Must(4, indx) = TRIM(ADJUSTL(ADJUSTR(standard_name_var(isubs))))//', scalar, series'
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_cv_sed .and. l_out_subs(isubs)) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.
      END DO

      DO isubs = 1, ntrc_subs
         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_ws'
         vname_Must(2, indx) = TRIM(long_name_var(isubs))//' settling velocity'
         vname_Must(3, indx) = "m/s"
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_ws .and. l_out_subs(isubs) .and. &
             ((isubs .GE. imud1) .AND. (isubs .LE. imud2))) THEN
            outMust(indx) = .TRUE.
         END IF
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .FALSE.
      END DO

      DO isubs = 1, nvpc
         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_toce'
         vname_Must(2, indx) = 'critical shear stress'
         vname_Must(3, indx) = 'N/m2'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_toce .and. l_out_subs(isubs)) outMust(indx) = .TRUE.
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_flx_s2w'
         vname_Must(2, indx) = 'erosion flux'
         vname_Must(3, indx) = 'kg.m-2'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_flx_s2w_w2s .and. l_out_subs(isubs)) outMust(indx) = .TRUE.
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_flx_w2s'
         vname_Must(2, indx) = 'deposition flux'
         vname_Must(3, indx) = 'kg.m-2'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_flx_s2w_w2s .and. l_out_subs(isubs)) outMust(indx) = .TRUE.
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_pephm_fcor'
         vname_Must(2, indx) = 'Hindering exposure factor on toce'
         vname_Must(3, indx) = 'no units'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_pephm_fcor .and. l_out_subs(isubs)) outMust(indx) = .TRUE.
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_flx_bx'
         vname_Must(2, indx) = 'bedload flux along x-axis'
         vname_Must(3, indx) = 'kg/m/s'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_bedload .and. l_out_subs(isubs) .and. &
             ((isubs .GE. ibedload1) .AND. (isubs .LE. ibedload2))) THEN
            outMust(indx) = .TRUE.
         END IF
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_flx_by'
         vname_Must(2, indx) = 'bedload flux along y-axis'
         vname_Must(3, indx) = 'kg/m/s'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_bedload .and. l_out_subs(isubs) .and. &
             ((isubs .GE. ibedload1) .AND. (isubs .LE. ibedload2))) THEN
            outMust(indx) = .TRUE.
         END IF
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_bil_bedload'
         vname_Must(2, indx) = 'divergence of bedload flux'
         vname_Must(3, indx) = 'kg.m-2'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_bedload .and. l_out_subs(isubs) .and. &
             ((isubs .GE. ibedload1) .AND. (isubs .LE. ibedload2))) THEN
            outMust(indx) = .TRUE.
         END IF
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.

         indx = indx + 1
         vname_Must(1, indx) = TRIM(name_var(isubs))//'_fsusp'
         vname_Must(2, indx) = 'fraction of transport in suspension'
         vname_Must(3, indx) = 'no units'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_fsusp .and. l_out_subs(isubs) .and. &
             ((isubs .GE. ibedload1) .AND. (isubs .LE. ibedload2))) THEN
            outMust(indx) = .TRUE.
         END IF
         out2DMust(indx) = .TRUE.
         out3DsedMust(indx) = .FALSE.
      END DO
      indx = indx + 1
      vname_Must(1, indx) = 'frmudsup'
      vname_Must(2, indx) = 'mud fraction in the ksmax layer'
      vname_Must(3, indx) = 'no units'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_frmudsup) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'dzs_ksmax'
      vname_Must(2, indx) = 'layer thickness at sediment surface'
      vname_Must(3, indx) = 'meter'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_dzs_ksmax) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'z0sed'
      vname_Must(2, indx) = 'Skin roughness length'
      vname_Must(3, indx) = 'meter'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_z0sed) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      indx = indx + 1
      vname_Must(1, indx) = 'z0hydro'
      vname_Must(2, indx) = 'hydrodynamic roughness length'
      vname_Must(3, indx) = 'm'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_z0hydro) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 11 : flx_s2w_noncoh
      indx = indx + 1
      vname_Must(1, indx) = 'flx_s2w_noncoh'
      vname_Must(2, indx) = 'erosion flux of non-cohesive sediments (sum: isand1 to isand2)'
      vname_Must(3, indx) = 'kg.m-2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_flx_s2w_w2s) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 12 : flx_w2s_noncoh
      indx = indx + 1
      vname_Must(1, indx) = 'flx_w2s_noncoh'
      vname_Must(2, indx) = 'deposition flux of non-cohesive sediments (sum: isand1 to isand2)'
      vname_Must(3, indx) = 'kg.m-2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_flx_s2w_w2s) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 13 : flx_s2w_coh
      indx = indx + 1
      vname_Must(1, indx) = 'flx_s2w_coh'
      vname_Must(2, indx) = 'erosion flux of cohesive sediments (sum: imud1 to imud2)'
      vname_Must(3, indx) = 'kg.m-2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_flx_s2w_w2s) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 14 : flx_w2s_coh
      indx = indx + 1
      vname_Must(1, indx) = 'flx_w2s_coh'
      vname_Must(2, indx) = 'deposition flux of cohesive sediments (sum: imud1 to imud2)'
      vname_Must(3, indx) = 'kg.m-2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_flx_s2w_w2s) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 3 : dzs_aclay_comp_save
      indx = indx + 1
      vname_Must(1, indx) = 'dzs_aclay_comp_save'
      vname_Must(2, indx) = 'Theoretical active layer thickness Harris and Wiberg 1997'
      vname_Must(3, indx) = 'meter'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_theoric_active_layer) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 5 : tero_noncoh (cumulated time (in hours) elapsed in non cohesive regime)
      indx = indx + 1
      vname_Must(1, indx) = 'tero_noncoh'
      vname_Must(2, indx) = 'time elapsed in the non-cohesive erosion regime'
      vname_Must(3, indx) = 'hours'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_ero_details) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 6 : tero_coh (cumulated time (in hours) elapsed in cohesive regime)
      indx = indx + 1
      vname_Must(1, indx) = 'tero_coh'
      vname_Must(2, indx) = 'time elapsed in the cohesive erosion regime'
      vname_Must(3, indx) = 'hours'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_ero_details) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 7 : pct_iter_noncoh
      indx = indx + 1
      vname_Must(1, indx) = 'pct_iter_noncoh'
      vname_Must(2, indx) = 'part of erosion iterations in the non-cohesive regime'
      vname_Must(3, indx) = 'percent'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_ero_details) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 8 : pct_iter_coh
      indx = indx + 1
      vname_Must(1, indx) = 'pct_iter_coh'
      vname_Must(2, indx) = 'part of erosion iterations in the cohesive regime'
      vname_Must(3, indx) = 'percent'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_ero_details) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 9 : niter_ero
      indx = indx + 1
      vname_Must(1, indx) = 'niter_ero'
      vname_Must(2, indx) = 'Number of iterations in sed_erosion during time step'
      vname_Must(3, indx) = 'no units'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_outsed_ero_details) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 16 : flx_bx_int
      indx = indx + 1
      vname_Must(1, indx) = 'flx_bx_int'
      vname_Must(2, indx) = 'total bedload flux along  x-axis (sum: igrav1 to isand2)'
      vname_Must(3, indx) = 'kg/m/s'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_bedload .AND. l_outsed_bedload) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 17 : flx_by_int
      indx = indx + 1
      vname_Must(1, indx) = 'flx_by_int'
      vname_Must(2, indx) = 'total bedload flux along y-axis (sum: igrav1 to isand2)'
      vname_Must(3, indx) = 'kg/m/s'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_bedload .AND. l_outsed_bedload) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      ! 18 : bil_bedload_int
      indx = indx + 1
      vname_Must(1, indx) = 'bil_bedload_int'
      vname_Must(2, indx) = 'divergence of total bedload flux (sum: igrav1 to isand2)'
      vname_Must(3, indx) = 'kg/m2'
      vname_Must(4, indx) = ' '
      vname_Must(5, indx) = ' '
      vname_Must(6, indx) = ' '
      vname_Must(7, indx) = ' '
      IF (l_bedload .AND. l_outsed_bedload) outMust(indx) = .TRUE.
      out2DMust(indx) = .TRUE.
      out3DsedMust(indx) = .FALSE.

      IF (l_dyn_insed) THEN
         indx = indx + 1
         vname_Must(1, indx) = 'loadograv'
         vname_Must(2, indx) = 'excess of interstitial water pressure in the middle of the layer'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'sigmadjge'
         vname_Must(2, indx) = 'sigma unseparated (without the share of water)'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'sigmapsg'
         vname_Must(2, indx) = 'effective stress (transmitted from grain to grain)'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'stateconsol'
         vname_Must(2, indx) = 'state of consolidation indicator'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'permeab'
         vname_Must(2, indx) = 'permeability'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'hinder'
         vname_Must(2, indx) = 'shackling sand / gravel between 0 and 1'
         vname_Must(3, indx) = 'no unit'
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'sed_rate'
         vname_Must(2, indx) = 'advection speed of mud particles'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.

         indx = indx + 1
         vname_Must(1, indx) = 'dtsdzs'
         vname_Must(2, indx) = 'dtsdzs'
         vname_Must(3, indx) = ' '
         vname_Must(4, indx) = ' '
         vname_Must(5, indx) = ' '
         vname_Must(6, indx) = ' '
         vname_Must(7, indx) = ' '
         IF (l_outsed_consolidation) outMust(indx) = .TRUE.
         out2DMust(indx) = .FALSE.
         out3DsedMust(indx) = .TRUE.
      END IF

   END SUBROUTINE mustang_init_vname

!!==========================================================================================================

   SUBROUTINE mustang_morphoinit(ifirst, ilast, jfirst, jlast)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE morphoinit  ***
      !&E
      !&E ** Purpose : initialization of hsed, hsed_previous
      !&E ** Called by :  mustang_init_main
      !&E--------------------------------------------------------------------------

    !! * Arguments
      INTEGER, INTENT(IN)                    :: ifirst, ilast, jfirst, jlast
    !! * Local declarations
      INTEGER :: i, j, k

    !!  initialisation of hsed  inside the domain  !!!
    !!  eliminate the meshes at open boundaries ??? not reuse from MARS? TODO or not ?
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      DO j = jfirst, jlast
      DO i = ifirst, ilast
         !  WARNING : not in first and last mesh on i and j axis (boundaries) ! ??? not reuse from MARS? TODO or not ?
         hsed(i, j) = 0.0_rsh
         DO k = ksmi(i, j), ksma(i, j)
            hsed(i, j) = hsed(i, j) + dzs(k, i, j)
         END DO

         IF (l_morphocoupl) THEN
            !  WARNING: not in first and last mesh on i and j axis (boundaries)! ??? not reuse from MARS? TODO or not ?
            hsed_previous(i, j) = hsed(i, j)
         END IF        ! endif l_morphocoupl
      END DO
      END DO

   END SUBROUTINE mustang_morphoinit
!!===========================================================================

#if defined MORPHODYN
   SUBROUTINE mustang_morphoinit_dh(ifirst, ilast, jfirst, jlast, dhsed)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE morphoinit_dh  ***
      !&E
      !&E ** Purpose : initialization of dhsed (morphodynamic bathymetry change)
      !&E ** Called by :  mustang_init_main
      !&E--------------------------------------------------------------------------

    !! * Arguments
      INTEGER, INTENT(IN)                    :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(INOUT) :: dhsed
    !! * Local declarations
      INTEGER :: i, j

      DO j = jfirst, jlast
      DO i = ifirst, ilast
         IF (l_morphocoupl) THEN
            dhsed(i, j) = hsed_previous(i, j) - hsed(i, j)
         END IF
      END DO
      END DO

   END SUBROUTINE mustang_morphoinit_dh
!!===========================================================================
#endif

   SUBROUTINE mustang_alloc()
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_alloc  ***
      !&E
      !&E ** Purpose : allocation of arrays relative to sediment
      !&E
      !&E ** Called by : mustang_init
      !&E
      !&E--------------------------------------------------------------------------

    !! * Local declarations
      INTEGER :: iv

    !! * Executable part
      ALLOCATE (ws_sand(nvp))
      ALLOCATE (diamstar(nvp))
      ALLOCATE (rosmrowsros(nvp))
      ALLOCATE (stresscri0(nvp))
      ALLOCATE (tetacri0(nvp))
      ALLOCATE (typart(-1:nv_adv))
      typart(-1:0) = 0.0_rsh
      typart(1:nvpc) = 1.0_rsh
      typart(nvpc + 1:nv_adv) = 0.0_rsh
      ALLOCATE (E0_sand(nvp))
      E0_sand(1:nvp) = 0.0_rsh
      IF (l_diss_insed) ALLOCATE (ivdiss(-1:nv_adv - nvp))

      !  allocation of spatial variables
      ALLOCATE (ksmi(GLOBAL_2D_ARRAY))
      ALLOCATE (ksma(GLOBAL_2D_ARRAY))
      ALLOCATE (hsed(GLOBAL_2D_ARRAY))
      ALLOCATE (z0sed(GLOBAL_2D_ARRAY))
      ALLOCATE (tauskin(GLOBAL_2D_ARRAY))
      ALLOCATE (tauskin_c(GLOBAL_2D_ARRAY))
      ALLOCATE (tauskin_w(GLOBAL_2D_ARRAY))
      ALLOCATE (ustarbot(GLOBAL_2D_ARRAY))
      ALLOCATE (dzsmax(GLOBAL_2D_ARRAY))
      ALLOCATE (htot(GLOBAL_2D_ARRAY))
      ALLOCATE (alt_cw1(GLOBAL_2D_ARRAY))
      ALLOCATE (epn_bottom_MUSTANG(GLOBAL_2D_ARRAY))
      ALLOCATE (sal_bottom_MUSTANG(GLOBAL_2D_ARRAY))
      ALLOCATE (temp_bottom_MUSTANG(GLOBAL_2D_ARRAY))
      ALLOCATE (cw_bottom_MUSTANG(nv_tot, GLOBAL_2D_ARRAY))
      ALLOCATE (ws3_bottom_MUSTANG(nvp, GLOBAL_2D_ARRAY))
      ALLOCATE (roswat_bot(GLOBAL_2D_ARRAY))
      ksmi(GLOBAL_2D_ARRAY) = 0
      ksma(GLOBAL_2D_ARRAY) = 0
      hsed(GLOBAL_2D_ARRAY) = 0.0_rsh
      z0sed(GLOBAL_2D_ARRAY) = 0.0_rsh
      tauskin(GLOBAL_2D_ARRAY) = 0.0_rsh
      tauskin_c(GLOBAL_2D_ARRAY) = 0.0_rsh
      tauskin_w(GLOBAL_2D_ARRAY) = 0.0_rsh
      ustarbot(GLOBAL_2D_ARRAY) = 0.0_rsh
      dzsmax(GLOBAL_2D_ARRAY) = 0.0_rsh
      htot(GLOBAL_2D_ARRAY) = 0.0_rsh
      alt_cw1(GLOBAL_2D_ARRAY) = 0.0_rsh
      epn_bottom_MUSTANG(GLOBAL_2D_ARRAY) = 0.0_rsh
      sal_bottom_MUSTANG(GLOBAL_2D_ARRAY) = 0.0_rsh
      temp_bottom_MUSTANG(GLOBAL_2D_ARRAY) = 0.0_rsh
      cw_bottom_MUSTANG(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      ws3_bottom_MUSTANG(:, GLOBAL_2D_ARRAY) = 0.0_rsh
      roswat_bot(GLOBAL_2D_ARRAY) = 0.0_rsh
      IF (l_diss_insed) THEN
         ALLOCATE (phitemp_s(GLOBAL_2D_ARRAY))
         phitemp_s(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF
      ALLOCATE (sigmapsg(ksdmin:ksdmax))
      ALLOCATE (stateconsol(ksdmin:ksdmax))
      ALLOCATE (permeab(ksdmin:ksdmax))
      ALLOCATE (psi_sed(nvp))
      psi_sed(1:nvp) = 0.0_rsh

      ALLOCATE (rouse2D(nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (rouse2D_integral(nv_adv, GLOBAL_2D_ARRAY))
      rouse2D(1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      rouse2D_integral(1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh

      ALLOCATE (cv_sed(-1:nv_tot, ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (c_sedtot(ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (poro(ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (dzs(ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (flx_s2w(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (flx_w2s(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (flx_w2s_sum(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (corflux(nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (corfluy(nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (fludif(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (fluconsol(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (fluconsol_drycell(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (flu_dyninsed(-1:nv_adv, GLOBAL_2D_ARRAY))
      ALLOCATE (gradvit(N, GLOBAL_2D_ARRAY))

      cv_sed(-1:nv_tot, ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      c_sedtot(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      poro(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      dzs(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      flx_s2w(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      flx_w2s(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      flx_w2s_sum(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      corflux(1:nv_adv, GLOBAL_2D_ARRAY) = 1.0_rsh
      corfluy(1:nv_adv, GLOBAL_2D_ARRAY) = 1.0_rsh
      fludif(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      fluconsol(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      fluconsol_drycell(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      flu_dyninsed(-1:nv_adv, GLOBAL_2D_ARRAY) = 0.0_rsh
      gradvit(N, GLOBAL_2D_ARRAY) = 0.0_rsh

      ALLOCATE (poro_mud(ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (crel_mud(ksdmin:ksdmax, GLOBAL_2D_ARRAY))
      ALLOCATE (l_isitcohesive(GLOBAL_2D_ARRAY))
      poro_mud(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      crel_mud(ksdmin:ksdmax, GLOBAL_2D_ARRAY) = 0.0_rsh
      l_isitcohesive(GLOBAL_2D_ARRAY) = .FALSE.

      IF (l_bedload) THEN
         ALLOCATE (flx_bx(1:nvp, GLOBAL_2D_ARRAY)) ! Warning /Baptiste : m1p1 sur les 2 indices au lieu d1
         ALLOCATE (flx_by(1:nvp, GLOBAL_2D_ARRAY)) ! Warning /Baptiste : m1p1 sur les 2 indices au lieu d1
         ALLOCATE (slope_dhdx(GLOBAL_2D_ARRAY))
         ALLOCATE (slope_dhdy(GLOBAL_2D_ARRAY))
         ALLOCATE (sedimask_h0plusxe(GLOBAL_2D_ARRAY)) ! Warning /Baptiste : m1p1 sur les 2 indices au lieu d1
         flx_bx(1:nvp, GLOBAL_2D_ARRAY) = 0.0_rsh
         flx_by(1:nvp, GLOBAL_2D_ARRAY) = 0.0_rsh
         slope_dhdx(GLOBAL_2D_ARRAY) = 0.0_rsh
         slope_dhdy(GLOBAL_2D_ARRAY) = 0.0_rsh
         sedimask_h0plusxe(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF

      ! phieau_s2w/phieau_s2w_drycell/phieau_s2w_consol are only ever
      ! written/read inside IF (l_fluxwat_IWS) blocks - verified across
      ! mustang_core.F90 (both erosion/effdep bodies, mustang_eval_dissvar_IWSflux,
      ! sed_mustang_consol_diff_bioturb, two previously-unconditional writes to
      ! phieau_s2w_consol there now guarded too) and mustang_erolat.F90 -
      ! safe to guard the allocation as well.
      IF (l_fluxwat_IWS) THEN
         ALLOCATE (phieau_s2w(GLOBAL_2D_ARRAY))
         ALLOCATE (phieau_s2w_drycell(GLOBAL_2D_ARRAY))
         ALLOCATE (phieau_s2w_consol(GLOBAL_2D_ARRAY))
         phieau_s2w(GLOBAL_2D_ARRAY) = 0.0_rlg
         phieau_s2w_drycell(GLOBAL_2D_ARRAY) = 0.0_rlg
         phieau_s2w_consol(GLOBAL_2D_ARRAY) = 0.0_rlg
      END IF

      ALLOCATE (raphbx(GLOBAL_2D_ARRAY), raphby(GLOBAL_2D_ARRAY))
      ALLOCATE (tauskin_x(GLOBAL_2D_ARRAY), tauskin_y(GLOBAL_2D_ARRAY))
      raphbx(GLOBAL_2D_ARRAY) = 0.0_rsh
      raphby(GLOBAL_2D_ARRAY) = 0.0_rsh

      IF (l_erolat) THEN
         ALLOCATE (flx_s2w_corim1(-1:nv_adv, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_s2w_corip1(-1:nv_adv, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_s2w_corjm1(-1:nv_adv, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_s2w_corjp1(-1:nv_adv, GLOBAL_2D_ARRAY))
         IF (l_fluxwat_IWS) THEN
            ALLOCATE (phieau_s2w_corim1(GLOBAL_2D_ARRAY))
            ALLOCATE (phieau_s2w_corip1(GLOBAL_2D_ARRAY))
            ALLOCATE (phieau_s2w_corjm1(GLOBAL_2D_ARRAY))
            ALLOCATE (phieau_s2w_corjp1(GLOBAL_2D_ARRAY))
         END IF
      END IF

      IF (l_slipdeposit) THEN
         ALLOCATE (flx_w2s_corin(nvp, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_w2s_corim1(nvp, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_w2s_corip1(nvp, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_w2s_corjm1(nvp, GLOBAL_2D_ARRAY))
         ALLOCATE (flx_w2s_corjp1(nvp, GLOBAL_2D_ARRAY))
      END IF

      ! Initialization
      ALLOCATE (cini_sed(nv_state))
      DO iv = 1, nv_adv
         cini_sed(iv) = cini_sed_r(irk_fil(iv))*unit_modif_mudbio_N2dw(irk_fil(iv))
      END DO

      nv_use = nvp

      IF (l_diss_insed) THEN
         ! counting of dissolved variables for diffusion in the sediment
         ivdiss(:) = 0
         ivdiss(-1) = -1
         ivdiss(0) = 0
         DO iv = 1, nv_adv - nvp
            ivdiss(iv) = iv + nvp
         END DO
      END IF

      !  option morpho
    !!!!!!!!!!!!!!!!!!!!
      IF (l_morphocoupl) THEN
         ALLOCATE (hsed_previous(GLOBAL_2D_ARRAY))
         hsed_previous(GLOBAL_2D_ARRAY) = 0.0_rsh
      END IF

    !! declaration of the MUSTANG variables needed in the hydro model
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ALLOCATE (flx_s2w_CROCO(GLOBAL_2D_ARRAY, 1:NT))
      ALLOCATE (flx_w2s_CROCO(GLOBAL_2D_ARRAY, 1:NT))
      ALLOCATE (flx_w2s_sum_CROCO(GLOBAL_2D_ARRAY, 1:NT))
      flx_s2w_CROCO(GLOBAL_2D_ARRAY, 1:NT) = 0.0_rsh
      flx_w2s_CROCO(GLOBAL_2D_ARRAY, 1:NT) = 0.0_rsh
      flx_w2s_sum_CROCO(GLOBAL_2D_ARRAY, 1:NT) = 0.0_rsh
      IF (l_fluxwat_IWS .AND. l_diss_insed) THEN
         ALLOCATE (WATER_FLUX_INPUTS(GLOBAL_2D_ARRAY, 1:N)) ! not operationnal, stil to code **TODO**
         WATER_FLUX_INPUTS(GLOBAL_2D_ARRAY, 1:N) = 0.0_rsh
      END IF

   END SUBROUTINE mustang_alloc

#endif /* MUSTANG */

END MODULE mustang_initialize
