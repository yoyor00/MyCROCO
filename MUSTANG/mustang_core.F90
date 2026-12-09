! Copyright (C) 2022-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_SUBSTANCE_MUSTANG.txt

MODULE mustang_core

#include "cppdefs.h"

#if defined MUSTANG

   !&E==========================================================================
   !&E                   ***  MODULE  mustang_core  ***
   !&E
   !&E ** Purpose : concerns subroutines related to sediment dynamics
   !&E
   !&E ** Description :
   !&E     subroutine mustang_update      ! updates forcings and remoddeling sediment
   !&E     subroutine mustang_deposition     ! sedimentation  sediment
   !&E     subroutine mustang_morpho         ! update bathymetry with sediment thickness (morphodynamic)
   !&E
   !&E     subroutine sed_mustang_comp_z0sed     ! computation of sediment roughness length (based on mean diameter)
   !&E     subroutine sed_mustang_comp_z0hydro   ! computation of hydrodynamic roughness length (based on mean diameter)
   !&E     subroutine sed_mustang_depflx         ! computation of deposition tendancy
   !&E     subroutine sed_mustang_sandconcextrap ! extrapolation of sand concentration
   !&E     subroutine sed_mustang_erosion        ! computes erosion thickness
   !&E     subroutine sed_mustang_comp_tocr_mixsed    ! critical shear stress for erosion (Pa)
   !&E     subroutine sed_mustang_comp_eros_flx ! comp_eros_flx : erosion flux (kg/m2/s)
   !&E     subroutine sed_mustang_effdep         ! effective deposition
   !&E     subroutine mustang_merge_bottomlayers         ! fusion of two first bottom layers
   !&E     subroutine sed_mustang_slipdepo       ! slip lateral deposit
   !&E     subroutine sed_mustang_split_surflayer ! splitting surface layer when too thick if l_splitlayersurf
   !&E     subroutine sed_mustang_consol_diff_bioturb
   !&E     subroutine sed_mustang_coefbioturb_part        ! estimating bioturbation  coefficients in the sediment
   !&E     subroutine sed_mustang_coefbioturb_diss        ! estimating  biodiffusion coefficients in the sediment
   !&E     subroutine sed_mustang_constitutivrel  !
   !&E     subroutine sed_mustang_outres        ! preparation of the tables of results to be written according to the choice of the user
   !&E     subroutine sed_mustang_interpout_dzs ! interpolation of  output layer thickness
   !&E     subroutine sed_mustang_interpout_cvs ! interpolation of sediment concentrations in output layers
   !&E     subroutine mustang_manage_active_layer  ! thickness et composition of active layer
   !&E     subroutine mustang_merge_surflayers    ! fusion of two surficial sediment layers + poro
   !&E     subroutine mustang_comp_eros_flx_indep  ! erosion flux but independant between sediment classes
   !&E     subroutine mustang_borne_and_apply_erosion_tot
   !&E     subroutine mustang_manage_small_mass_in_ksmax
   !&E     subroutine mustang_comp_poro_mixsed  ! porosity estimation in case of non-cohesive/cohesive sediment mixtures
   !&E     subroutine mustang_eval_bedload            ! bedload transport
   !&E     subroutine mustang_eval_dissvar_IWSflux            ! dissolved variables in interstitial waters and fluxes at interface water-sed
   !&E     FUNCTION isitcohesive                ! function which return TRUE if sediment is cohesif (.F. if not)
   !&E     FUNCTION mustang_E0sand              ! function to compute E0 sand

   !&E  **********************************************************************
   !&E  *** requires to have advected substances in a specific order       ***
   !&E  ***  in water : cw (iv,k) k=1,kmax=N bottom to surface  ***
   !&E  ***  in sediment : cs (iv,k) k=ksdmin,ksdmax                       ***
   !&E  ***                                                                ***
   !&E  ***       First nvp particulate substances                         ***
   !&E  ***    first GRAVEL (indices igrav1 to igrav2) : coarser to finer  ***
   !&E  ***    then  SAND (isand1=igrav1+1 to isand2) : coarser to finer   ***
   !&E  ***    then MUDS (imud1=isand2+1 to imud2                          ***
   !&E  ***                                                                ***
   !&E  ***    then nvd Dissolved substances                               ***
   !&E  ***                                                                ***
   !&E  **********************************************************************
   !&E
   !&E     Used with specific date issued for hydrodynamic module : conversion in coupleur_mustang.F90
   !&E       kmax : number of layers in water column
   !&E       h0fond : residual water thickness (in m). This thickness is added to the computed water level (xe)
   !&E                to avoid possible mass loss during drying (due to the fact that the scheme for water continuity is not positive)
   !&E       rho0 : reference sea water density (in kg/m3)
   !&E       dt : time step
   !&E
   !&E     Used with specific data issued for substances module :
   !&E       nv_adv : number of advected (transported) state variables
   !&E       nv_tot : total number of  variables (state+intermediate+driving..)
   !&E       nv_mud : total number of  variables type MUDS
   !&E       nvp :  number of particulate advected variables
   !&E       nvpc :  number of constitutive particulate advected variables
   !&E       igrav1,igrav2 : first and last indices of gravel
   !&E       isand1,isand2 : first and last indices of sand (first : corsaer sand - last : finer sand)
   !&E       imud1,imud2 :first and last indices of mud
   !&E       typart(1:nv_state) : =0 for non-constitutive part. variable, typart=1 for constitutive particulate variable
   !&E       ws_free_opt,ws_free_para,ws_free_min,ws_free_max,ws_hind_opt,ws_hind_para : parameters defininf settling velocities
   !&E       water concentrations [cw(iv,k)] iv=1:nv_tot & k=1:kmax  (Unity : Masse/m3 of water)
   !&E       sediment concentrations [cs(iv,k)] iv=-1:nv_tot & k=ksdmin:ksdmax
   !&E                                iv=-1 : temperature  - iv=0 : salinity
   !&E                                iv=1,nvpc => Unity : kg/m3 of total dry sediment
   !&E                                iv=nvpc+1,nvp => Unity : Masse/m3 of total dry sediment
   !&E                                iv=nvp+1,nv_state => Unity : Masse/m3 of interstitial water
   !&E       tocd : critical stress of deposition
   !&E       irkm_var_assoc : number of the constitutive particulate variable associated with a non constitutive particulate variable (both have same settling velocity)
   !&E                        If = 0, particulate variable with its own settling velocity (or dissolved variable)
   !&E
   !&E===================================================================================================================

   !! variables  SUBSTANCE and variable from croco known via
   USE substance_com
   USE substance_hydro_interface

   USE mustang_com
   USE mustang_coupler
   USE croco_namelist, ONLY: rho0

   IMPLICIT NONE

   !! * Accessibility
   ! functions & routines of this module, called outside :
   PUBLIC mustang_update, mustang_deposition, sed_mustang_outres
   PUBLIC mustang_reconstruct_rouse2D_profile
   PUBLIC sed_mustang_comp_z0hydro, mustang_E0sand
#if defined MORPHODYN
   PUBLIC mustang_morpho
#endif
   PUBLIC mustang_comp_poro_mixsed
   PUBLIC sed_mustang_split_surflayer

   PRIVATE

CONTAINS

!!==============================================================================
   SUBROUTINE mustang_update(ifirst, ilast, jfirst, jlast, &
                             WATER_CONCENTRATION, z0hydro, &
                             ubar, vbar, &
                             saliref_lin, temperef_lin, dt_true)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_update ***
      !&E
      !&E ** Purpose : update forcings (bottom stress, u* , settling velocities..)
      !&E               + remodelling (erosion, consolidation, diffusion, bioturbation
      !&E               (only inside the domain, not at boundaries)
      !&E
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E         parametres ref  :rho0, saliref_lin,temperef_lin
      !&E         time  :dt_true,t (DOUBLE PRECISION)
      !&E         hydro  :ubar,vbar
      !&E         concentrations  : WATER_CONCENTRATION,SALINITY_MOD,TEMPERATURE_MOD
      !&E         [settling velocities (transmitted as argument or by USE as in MARS or in CROCO)]
      !&E
      !&E  arguments OUT:
      !&E         [settling velocities ]
      !&E         and the sediment has been remodelled
      !&E          cv_sed, dzs, ksma, poro have changed
      !&E
      !&E ** Called by :  step before mouvement and transport equations
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
      USE mustang_croco, ONLY: sed_mustang_settlveloc
      USE mustang_croco, ONLY: sed_skinstress
      USE mustang_croco, ONLY: sed_gradvit
      USE mustang_croco, ONLY: sed_bottom_slope
      USE mustang_croco, ONLY: sed_bedload_bc_edges
#if defined MPI
      USE mustang_croco, ONLY: sed_exchange_flxbedload
      USE mustang_croco, ONLY: sed_exchange_maskbedload
#endif

      USE mustang_croco, ONLY: sed_obc_corflu
      USE mustang_croco, ONLY: sed_meshedges_corflu
#if defined EW_PERIODIC || defined NS_PERIODIC || defined MPI
      USE mustang_croco, ONLY: sed_exchange_corflu
#endif

#if defined key_BLOOM_insed && defined key_oxygen && ! defined key_biolo_opt2
      USE bloom, ONLY: bloom_reactions_in_sed, p_txfiltbenthmax
#endif
      USE flocmod, ONLY: flocmod_main
#ifdef OBSTRUCTION
      USE OBSTRUCTIONS1DV, ONLY: o1dv_comp_z0sedim
      USE com_OBSTRUCTIONS, ONLY: obst_position, obst_height, obst_dens_inst, obst_width_inst
#endif
      USE mustang_dredging, ONLY: l_dredging, dredging_main
      USE mustang_erolat, ONLY: lateral_erosion_reset, lateral_erosion_apply

   !! * Arguments
      INTEGER, INTENT(IN)                                       :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), INTENT(IN)                                 :: saliref_lin, temperef_lin
      REAL(KIND=rlg), INTENT(IN)                                 :: dt_true
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(INOUT) :: z0hydro
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN) :: ubar
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN) :: vbar
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, N, 3, NT), INTENT(INOUT) :: WATER_CONCENTRATION

   !! * Local declarations
      INTEGER        ::  i, j, k, iv, ivp, ksmin, ksmax, iappel
      REAL(KIND=rsh) ::  dtinv
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY) :: workexch
   !!---------------------------------------------------------------------------
   !! * Executable part

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!     COUPLING Z0 hydro : update z0hydro  if l_z0_coupl      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_z0hydro_coupl) CALL sed_mustang_comp_z0hydro(ifirst, ilast, jfirst, jlast, z0hydro)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!! PRELIMINARY EVALUATIONS FOR COUPLING !!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! coupler for some calculations specific to each model ==> htot, alt_cw1, epn_bottom
      ! + computation of bottom concentrations..
      iappel = 1
      CALL coupl_conv2mustang(ifirst, ilast, jfirst, jlast, iappel, &
                              WATER_CONCENTRATION)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!! FORCING :    bottom shear stress (tauskin)!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! Update sediment roughness length
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if (.not. l_z0seduni) then
         call sed_mustang_comp_z0sed(ifirst, ilast, jfirst, jlast)
      end if

#ifdef OBSTRUCTION
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            z0sed(i, j) = o1dv_comp_z0sedim(obst_position(:, i, j), obst_height(:, i, j), &
                                            obst_width_inst(:, i, j), obst_dens_inst(:, i, j), z0sed(i, j))
         END DO
      END DO
#endif

      call sed_skinstress(ifirst, ilast, jfirst, jlast)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!! FORCING : G dU/dz (taux de cisaillement : shear rate)   !!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! computing  gradvit - depending on hydro code ==> in mustang_HYDROCODE.F90
      ! out : gradvit in common mustang_com
      call sed_gradvit(ifirst, ilast, jfirst, jlast)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!! vitesse de chute : settling rate     !!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      call sed_mustang_settlveloc(ifirst, ilast, jfirst, jlast, &
                                  WATER_CONCENTRATION)

      IF (l_flocmod) THEN
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!! FLOCMOD :    compute aggregation /fragmentation processes  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         DO j = jfirst, jlast
            DO i = ifirst, ilast
               IF (htot(i, j) > h0fond) THEN
                  DO k = 1, N
                     CALL flocmod_main(dt_true, &
                                       WATER_CONCENTRATION(i, j, k, nstp, itsubs1 - 1 + imud1:itsubs1 - 1 + nvpc), &
                                       gradvit(k, i, j))
                  END DO
               END IF
            END DO
         END DO

      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!! tendance au depot : deposit tendency   flx_w2s (m.s-1) !!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      CALL sed_mustang_depflx(ifirst, ilast, jfirst, jlast)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!! Correction for sand horizontal transport  corflux,corfluy ,flx_w2s(sand)  !!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      CALL sed_mustang_sandconcextrap(ifirst, ilast, jfirst, jlast)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!! interpolation of corflux,corfluy at mesh edges  and                               !!
!!!!!! treatment of corflux,corfluy at grid corners and exchange between MPI processors  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_corflux .and. (isand2 .GE. 1)) THEN
         CALL sed_obc_corflu(ifirst, ilast, jfirst, jlast)
#if defined EW_PERIODIC || defined NS_PERIODIC || defined MPI
         CALL sed_exchange_corflu(ifirst, ilast, jfirst, jlast, 0)
#endif
         ! corflux are interpolated on mesh edges (in u & v)
         ! depends on model mesh (ARAKAWA grid), coded in mustang_croco
         CALL sed_meshedges_corflu(ifirst, ilast, jfirst, jlast)
         CALL sed_obc_corflu(ifirst, ilast, jfirst, jlast)
#if defined EW_PERIODIC || defined NS_PERIODIC || defined MPI
         CALL sed_exchange_corflu(ifirst, ilast, jfirst, jlast, 1)
#endif
        !! for substances which are sorbed or associated with sand variables
         DO ivp = nvpc + 1, nvp
            IF (irkm_var_assoc(ivp) .NE. 0 .AND. irkm_var_assoc(ivp) .LT. imud1) THEN
               corflux(ivp, :, :) = corflux(irkm_var_assoc(ivp), :, :)
               corfluy(ivp, :, :) = corfluy(irkm_var_assoc(ivp), :, :)
            END IF
         END DO
      END IF

      dtinv = 1.0_rsh/REAL(dt_true, rsh)

      IF (l_diss_insed) THEN
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! TEMERATURE in SEDIMENT                             !!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         CALL sed_mustang_Temperatur_in_sed(ifirst, ilast, jfirst, jlast, dt_true, dtinv)
      END IF

#if defined key_BLOOM_insed && defined key_oxygen && ! defined key_biolo_opt2
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! BIO PROCESSES in SEDIMENT                                        !!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      CALL bloom_reactions_in_sed(ifirst, ilast, jfirst, jlast, dt_true)

! #if defined key_MARS && defined key_MPI_2D
!     IF(p_txfiltbenthmax .NE. 0.0_rsh) THEN
!      CALL sed_exchange_cvwat_MARS(WATER_CONCENTRATION)
!     ENDIF
! #else
!             !! To Program
! #endif

#endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! CONSOLIDATION & DIFFUSION   !!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_dyn_insed) CALL sed_mustang_consol_diff_bioturb(ifirst, ilast, jfirst, jlast, &
                                                            saliref_lin, temperef_lin, dt_true)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!          EROSION             !!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      IF (l_erolat) CALL lateral_erosion_reset()

      IF (l_bedload) THEN
! initialization BEDLOAD fluxes and masks
         flx_bx(:, :, :) = 0.0_rsh
         flx_by(:, :, :) = 0.0_rsh

         sedimask_h0plusxe(:, :) = 0.0_rsh
         DO j = jfirst - 1, jlast + 1
            DO i = ifirst - 1, ilast + 1
               IF (htot(i, j) .GT. hmin_bedload) THEN
                  sedimask_h0plusxe(i, j) = 1.0_rsh
               END IF
            END DO
         END DO
#if defined MPI
         CALL sed_exchange_maskbedload(ifirst, ilast, jfirst, jlast)
#endif

#if defined MORPHODYN
         IF (l_slope_effect_bedload .AND. it_morphoYes == 1) THEN
            CALL sed_bottom_slope(ifirst, ilast, jfirst, jlast, h)
            it_morphoYes = 0
         END IF
#endif
      END IF

      CALL sed_mustang_erosion(ifirst, ilast, jfirst, jlast, dtinv, &
                               ubar, vbar, dt_true)
      IF (l_bedload) THEN
         CALL sed_bedload_bc_edges(ifirst, ilast, jfirst, jlast)
#if defined MPI
         call sed_exchange_flxbedload(ifirst, ilast, jfirst, jlast)
#endif
      END IF

      IF (l_erolat) CALL lateral_erosion_apply(ifirst, ilast, jfirst, jlast, dtinv)

      IF (l_dredging) THEN
         CALL dredging_main(ifirst, ilast, jfirst, jlast, WATER_CONCENTRATION, z_w, h, hsed, &
                            dzs, ksmi, ksma, cv_sed, c_sedtot)
      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! save cumulated erosion Fluxes  of constitutive particulate variables !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      IF (l_outsed_flx_s2w_w2s) THEN
         DO j = jfirst, jlast
            DO i = ifirst, ilast
               DO iv = 1, nvpc
                  var2D_flx_s2w(iv, i, j) = var2D_flx_s2w(iv, i, j) + &
                                            flx_s2w(iv, i, j)*REAL(dt_true, rsh)
                  ! cumulate flx_s2w (in kg/m2 integrated on time step dt_true as for deposit flux )
               END DO
               DO iv = isand1, isand2
                  !flx_s2w_noncoh
                  var2D_flx_s2w_noncoh(i, j) = var2D_flx_s2w_noncoh(i, j) + &
                                               flx_s2w(iv, i, j)*REAL(dt_true, rsh)
               END DO
               DO iv = imud1, imud2
                  !flx_s2w_coh
                  var2D_flx_s2w_coh(i, j) = var2D_flx_s2w_coh(i, j) + &
                                            flx_s2w(iv, i, j)*REAL(dt_true, rsh)
               END DO
            END DO
         END DO
      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   conversion of deposit flux for  hydro code                                                        !!!!!
! + conversion of erosion flux                                                                         !!!!
! + water flux at interface sediment/water resulting from deposit at previous time step and of erosion  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      CALL coupl_mustang2hydro(ifirst, ilast, jfirst, jlast)

!!  not taking into account water fluxes threw sediment-water interface, unless
!!  l_fluxwat_IWS .and. l_diss_insed (not available yet in CROCO, has to be
!!  migrated from MARS)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!    taking into account the water flux from sediment to water in the bottom layer                   !!!!!!
!    due to erosion and consolidation                                                                !!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 !! WATER_FLUX_INPUT_BOTCELL = WATER_FLUX_INPUTS (k,i,j) in bottom cell = phieau(1,:,:)
      !phieau_CROCO(:,:,1)=phieau_CROCO(:,:,1)+phieau_s2w(:,:)/dt_true
      !phieau_s2w(:,:)=0.0_rlg

   END SUBROUTINE mustang_update

  !!==============================================================================

   SUBROUTINE mustang_deposition(ifirst, ilast, jfirst, jlast, &
                                 WATER_CONCENTRATION)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_deposition  ***
      !&E
      !&E ** Purpose : settling from water to sediment, sliding processes
      !&E                    and sediment sedimentation
      !&E               (only inside the domain, not at boundaries)
      !&E
      !&E         for MARS : ifirst=imin+2, ilast=imax-1, jfirst=jmin+2,  jlast=jmax-1
      !&E                    for interior processors : ifirst=limin, ilast=limax, jfirst=ljmin,  jlast=ljmax
      !&E
      !&E ** Description :
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E         concentrations  : WATER_CONCENTRATION,SALINITY_MOD,TEMPERATURE_MOD
      !&E
      !&E  arguments OUT:
      !&E
      !&E         the sediment has been remodelled
      !&E          cv_sed, dzs, ksma, poro have changed
      !&E
      !&E ** Called by :  step after transport equations
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
#if defined MPI
      USE mustang_croco, ONLY: sed_exchange_w2s
#endif
   !! * Arguments
      INTEGER, INTENT(IN)  :: ifirst, ilast, jfirst, jlast
#if defined key_BLOOM_insed
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, N, 3, NT), INTENT(INOUT)  :: WATER_CONCENTRATION
#else
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, N, 3, NT), INTENT(IN)  :: WATER_CONCENTRATION
#endif
   !! * Local declarations
      INTEGER        :: iappel, iexchge_MPI_cvwat
      INTEGER        :: iv, ivr, i, j, k
   !! * Executable part

      !deposit if strong bottom slope
      IF (l_slipdeposit) THEN
         flx_w2s_corim1(:, :, :) = 0.0_rsh
         flx_w2s_corip1(:, :, :) = 0.0_rsh
         flx_w2s_corjm1(:, :, :) = 0.0_rsh
         flx_w2s_corjp1(:, :, :) = 0.0_rsh
         flx_w2s_corin(:, :, :) = 0.0_rsh
      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!! coupler for some calculations specific to each model                  !!!!!!
!!!!! ==> htot, alt_cw1, epn_bottom and new bottom concentrations           !!!!!!
!!!!! and conversion of effectif deposit flux from hydro code to mustang    !!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      iappel = 2
      CALL coupl_conv2mustang(ifirst, ilast, jfirst, jlast, iappel, &
                              WATER_CONCENTRATION)

!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!! initialization
!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_diss_insed) THEN
         flx_w2s(nvp + 1:nv_adv, :, :) = 0.0_rsh
         flx_w2s(-1:0, :, :) = 0.0_rsh
      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!! deposit slip if steep slope (slidepo)        !!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (l_slipdeposit) THEN
         CALL sed_mustang_slipdepo(ifirst, ilast, jfirst, jlast)
#if defined MPI
         CALL sed_exchange_w2s(ifirst, ilast, jfirst, jlast)
#endif
      END IF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!! effective deposit after variables transport and settling =>  sedimentation   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call sed_mustang_effdep(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)

      IF (l_diss_insed) THEN
! T90 mortality/decay in sediment porewater
         DO iv = nvp + 1, nv_adv
            ivr = itsubs1 + iv - 1
            IF (t90(ivr) /= 0.0_rsh) THEN
               DO j = jfirst, jlast
                  DO i = ifirst, ilast
                     DO k = ksmi(i, j), ksma(i, j)
                        cv_sed(iv, k, i, j) = cv_sed(iv, k, i, j)*f90(ivr)
                     END DO
                  END DO
               END DO
            END IF
         END DO
      END IF

   END SUBROUTINE mustang_deposition

!!===========================================================================
#if defined MORPHODYN
   SUBROUTINE mustang_morpho(ifirst, ilast, jfirst, jlast, dhsed)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_morpho  ***
      !&E
      !&E ** Purpose : compute bathymetry variation dhsed (morphodynamic)
      !&E
      !&E ** Called by :  step, at the end
      !&E
      !&E--------------------------------------------------------------------------
    !! * Arguments
      INTEGER, INTENT(IN) :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(INOUT) :: dhsed
    !! * Local declarations
      INTEGER                  :: i, j, k
    !!--------------------------------------------------------------------------
    !! * Executable part

      DO j = jfirst, jlast
         DO i = ifirst, ilast
            hsed(i, j) = 0.0_rsh
            DO k = ksmi(i, j), ksma(i, j)
               hsed(i, j) = hsed(i, j) + dzs(k, i, j)
            END DO
            IF (l_MF_dhsed) THEN
               dhsed(i, j) = (hsed_previous(i, j) - hsed(i, j))*MF_dhsed
            ELSE
               dhsed(i, j) = hsed_previous(i, j) - hsed(i, j)
            END IF
            hsed_previous(i, j) = hsed(i, j)
         END DO
      END DO

      t_morpho = t_morpho + dt_morpho

!   bottom slope must be updated for bedload
      it_morphoYes = 1

   END SUBROUTINE mustang_morpho
#endif /* if defined MORPHODYN */
!===========================================================================

   SUBROUTINE sed_mustang_outres(ifirst, ilast, jfirst, jlast, nv_out, h0_out)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_outres  ***
      !&E
      !&E ** Purpose : preparation of output sediment variables before writing
      !&E
      !&E ** Description :
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E         nv_out : number of variables that will be written
      !&E         h0_out : writing depths
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
#ifdef key_BLOOM_insed
      USE comBIOLink, ONLY: ndiag_tot, ndiag_3d_sed, diag_3d_sed, diag_2d_sed, ndiag_1d, ndiag_2d, ndiag_2d_sed
#endif

   !! * Arguments
      INTEGER, INTENT(IN)                                     :: ifirst, ilast, jfirst, jlast, nv_out
      REAL(KIND=riosh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)   :: h0_out
      LOGICAL, DIMENSION(GLOBAL_2D_ARRAY)        :: mask_h0
   !! * Local declarations
      INTEGER        :: i, j, k, l
      REAL(KIND=rsh) :: eptmp, eptmp1, cstmp, epintbottom, dzs_estim, unitmudbinv, sumdzs

   !! * Executable part

      ! calculation of masks at time t
      mask_h0(:, :) = .TRUE.
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (h0_out(i, j) .NE. -valmanq .AND. ksma(i, j) > 0) mask_h0(i, j) = .FALSE.
         END DO
      END DO

      ! preparation of hsed
      IF (l_outsed_hsed) var2D_hsed(GLOBAL_2D_ARRAY) = -rg_valmanq_io

#ifdef key_BLOOM_insed
      IF (l_out_subs_diag_sed) THEN
         var2D_diagsed(GLOBAL_2D_ARRAY, :) = -rg_valmanq_io
      END IF
#endif

      DO j = jfirst, jlast
      DO i = ifirst, ilast
         IF (mask_h0(i, j)) THEN
            IF (l_outsed_hsed) var2D_hsed(i, j) = -rg_valmanq_io
#ifdef key_BLOOM_insed
            IF (l_out_subs_diag_sed) var2D_diagsed(i, j, :) = -rg_valmanq_io
#endif
         ELSE
            IF (l_outsed_hsed) THEN
               sumdzs = 0.0_rsh
               DO k = ksdmin, ksma(i, j)
                  sumdzs = sumdzs + dzs(k, i, j)
               END DO
               var2D_hsed(i, j) = sumdzs
            END IF
#ifdef key_BLOOM_insed
            IF (l_out_subs_diag_sed) THEN
               var2D_diagsed(i, j, ndiag_1d + ndiag_2d - ndiag_2d_sed + 1:ndiag_1d + ndiag_2d) = &
                  diag_2d_sed(ndiag_1d + ndiag_2d - ndiag_2d_sed + 1:ndiag_1d + ndiag_2d, i, j)
            END IF
#endif
         END IF
      END DO
      END DO

!preparation of 3D arrays - interpolation according to the user's choice
!var3D_dzs : thickness of sediment layers
      IF (l_outsed_dzs) THEN
         var3D_dzs(:, :, :) = 0.0_rsh
         CALL sed_mustang_interpout_dzs(ifirst, ilast, jfirst, jlast, mask_h0)
      END IF

!preparation of 3D arrays - interpolation according to the user's choice
!var3D_TEMP, var3D_SAL : temperature and salinity
      IF (l_outsed_temp_sed) THEN
         var3D_TEMP(:, :, :) = 0.0_rsh
         unitmudbinv = 1._rsh
         CALL sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, unitmudbinv, &
                                        mask_h0, cv_sed(-1, :, :, :), var3D_TEMP)
      END IF
      IF (l_outsed_salt_sed) THEN
         var3D_SAL(:, :, :) = 0.0_rsh
         unitmudbinv = 1._rsh
         CALL sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, unitmudbinv, &
                                        mask_h0, cv_sed(0, :, :, :), var3D_SAL)
      END IF

!preparation of 3D arrays - interpolation according to the user's choice
!var3D_cvsed : substance concentrations in sediment
      IF (l_outsed_cv_sed) THEN
         DO l = 1, nv_out
            unitmudbinv = 1._rsh/unit_modif_mudbio_N2dw(irk_fil(l))
            var3D_cvsed(:, :, :, l) = 0.0_rsh
            CALL sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, unitmudbinv, mask_h0, &
                                           cv_sed(l, :, :, :), var3D_cvsed(:, :, :, l))
         END DO
      END IF

!preparation of 3D arrays - interpolation according to the user's choice
!var3D_poro : porosity in sediment
      IF (l_outsed_poro) THEN
         unitmudbinv = 1._rsh
         var3D_poro(:, :, :) = 0.0_rsh
         CALL sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, unitmudbinv, mask_h0, &
                                        poro(:, :, :), var3D_poro(:, :, :))
      END IF

#ifdef key_BLOOM_insed
      IF (l_out_subs_diag_sed) THEN
!preparation of 3D arrays - interpolation according to the user's choice
!var3D_diagsed : diagnostics variables 3D in sediment
         DO l = ndiag_tot - ndiag_3d_sed + 1, ndiag_tot
            var3D_diagsed(:, :, :, l) = 0.0_rsh
            unitmudbinv = 1._rsh
            CALL sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, unitmudbinv, mask_h0, &
                                           diag_3d_sed(l, :, :, :), var3D_diagsed(:, :, :, l))
         END DO
      END IF
#endif

   END SUBROUTINE sed_mustang_outres

!===========================================================================

   SUBROUTINE sed_mustang_interpout_dzs(ifirst, ilast, jfirst, jlast, mask_h0)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_interpout_dzs  ***
      !&E
      !&E ** Purpose : interpolation sediment thickness for output
      !&E
      !&E ** Description :
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E         mask_h0 : mask for writing
      !&E
      !&E ** Called by :  sed_mustang_outres
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)                              :: ifirst, ilast, jfirst, jlast
      LOGICAL, DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)     :: mask_h0
   !! * Local declarations
      INTEGER              :: i, j, k, kniv, finkniv
      REAL(KIND=rsh)       :: eptmp

   !! * Executable part
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (mask_h0(i, j)) THEN
               var3D_dzs(:, i, j) = -rg_valmanq_io
            ELSE
               IF (choice_nivsed_out == 1) THEN
                  ! all layers are saved - k=1 bottom layer
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     var3D_dzs(ksdmin:ksma(i, j), i, j) = dzs(ksdmin:ksma(i, j), i, j)
                  ELSE
                     var3D_dzs(:, i, j) = -rg_valmanq_io
                  END IF

               ELSE IF (choice_nivsed_out == 2) THEN
                  ! nk_nivsed_out layers are saved (from surface) - k=1 most deep layer
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     DO kniv = 1, nk_nivsed_out
                        k = ksma(i, j) - nk_nivsed_out + kniv
                        IF (k >= 1) THEN
                           var3D_dzs(kniv, i, j) = dzs(k, i, j)
                        ELSE
                           var3D_dzs(kniv, i, j) = -rg_valmanq_io
                        END IF
                     END DO
                  ELSE
                     var3D_dzs(:, i, j) = -rg_valmanq_io
                  END IF

               ELSE IF (choice_nivsed_out == 3) THEN
                  ! all layers till a max thickness given in paramustang.txt - k=1 : surface layer
                  ! last layer is the layer in which the bottom level exceeds the maximum thickness
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     eptmp = 0.0_rsh
                     finkniv = 0
                     var3D_dzs(:, i, j) = 0.
                     kniv = 1
                     DO k = ksma(i, j), ksmi(i, j), -1
                        eptmp = eptmp + dzs(k, i, j)
                        IF (eptmp < epmax_nivsed_out) THEN
                           var3D_dzs(kniv, i, j) = dzs(k, i, j)
                           kniv = kniv + 1
                        ELSE
                           finkniv = 1
                           IF (kniv <= nk_nivsed_out) THEN
                              var3D_dzs(kniv, i, j) = var3D_dzs(kniv, i, j) + dzs(k, i, j)
                           END IF
                        END IF
                     END DO
                  ELSE
                     var3D_dzs(:, i, j) = -rg_valmanq_io
                  END IF

               ELSE IF (choice_nivsed_out == 4) THEN
                  ! a fixed number af layers is saved whith constant and fixed thickness given in paramustang.txt - k=1 : surface layer
                  ! the last layer in addition integrates the results till the bottom sediment
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     eptmp = 0.0_rsh
                     kniv = 1
                     finkniv = 0
                     var3D_dzs(:, i, j) = -rg_valmanq_io
                     k = ksma(i, j)
                     DO WHILE (k >= ksdmin .AND. finkniv == 0)
                        eptmp = eptmp + dzs(k, i, j)
                        IF (eptmp < ep_nivsed_outp1(kniv) .AND. kniv == nk_nivsed_out) THEN
                           var3D_dzs(kniv, i, j) = var2D_hsed(i, j) - SUM(var3D_dzs(1:kniv - 1, i, j))
                           finkniv = 1
                        ELSE IF (eptmp < ep_nivsed_outp1(kniv)) THEN
                           var3D_dzs(kniv, i, j) = ep_nivsed_outp1(kniv)
                           eptmp = eptmp - ep_nivsed_outp1(kniv)
                           kniv = kniv + 1
                           IF (eptmp > 0) k = k + 1
                        ELSE
                           DO WHILE (eptmp > ep_nivsed_outp1(kniv) .AND. finkniv == 0)
                              eptmp = eptmp - ep_nivsed_outp1(kniv)
                              IF (kniv < nk_nivsed_out) THEN
                                 var3D_dzs(kniv, i, j) = ep_nivsed_outp1(kniv)
                                 kniv = kniv + 1
                              ELSE                                ! kniv=nk_nivsed_out
                                 var3D_dzs(kniv, i, j) = var2D_hsed(i, j) - SUM(var3D_dzs(1:kniv - 1, i, j))
                                 finkniv = 1
                              END IF
                           END DO
                        END IF
                        k = k - 1
                     END DO
                     IF (k == 0 .AND. finkniv == 0) THEN
                        IF (eptmp > 0.0_rsh) THEN
                           var3D_dzs(kniv, i, j) = eptmp
                           finkniv = 1
                        ELSE
                           var3D_dzs(kniv - 1, i, j) = var3D_dzs(kniv - 1, i, j) + eptmp
                           finkniv = 1
                        END IF
                     END IF
                  ELSE
                     var3D_dzs(:, i, j) = -rg_valmanq_io
                  END IF
               END IF
            END IF
         END DO
      END DO

   END SUBROUTINE sed_mustang_interpout_dzs

!===========================================================================

   SUBROUTINE sed_mustang_interpout_cvs(ifirst, ilast, jfirst, jlast, &
                                        unitmudbinv, mask_h0, var3D, var3D_cvs)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_interpout_cvs  ***
      !&E
      !&E ** Purpose : interpolation sediment concentration for output
      !&E
      !&E ** Description :
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E         mask_h0 : mask for writing
      !&E         var3D   : 3D variables to interpolate
      !&E         unitmudbinv   : 1/unit_modif_mudbio_N2dw
      !&E
      !&E  arguments OUT:
      !&E         var3D_cvs   : interpolated 3D variables to write
      !&E
      !&E ** Called by  :  sed_mustang_outres
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)                                                 :: ifirst, ilast, jfirst, jlast
      LOGICAL, DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)                        :: mask_h0
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax, GLOBAL_2D_ARRAY), INTENT(IN)   ::  var3D
      REAL(KIND=riosh), DIMENSION(nk_nivsed_out, GLOBAL_2D_ARRAY), INTENT(OUT)  ::  var3D_cvs
      REAL(KIND=rsh), INTENT(IN)                                           :: unitmudbinv

   !! * Local declarations
      INTEGER              :: i, j, k, kniv, finkniv
      REAL(KIND=rsh)       :: eptmp, eptmp1, cstmp, epintbottom

   !! * Executable part

      DO j = jfirst, jlast
         DO i = ifirst, ilast

            IF (mask_h0(i, j)) THEN
               var3D_cvs(:, i, j) = -rg_valmanq_io
            ELSE

               IF (choice_nivsed_out == 1) THEN
                  ! all layers are saved - k=1 bottom layer
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     var3D_cvs(ksdmin:ksma(i, j), i, j) = var3D(ksdmin:ksma(i, j), i, j)*unitmudbinv
                     var3D_cvs(ksma(i, j) + 1:nk_nivsed_out, i, j) = -rg_valmanq_io
                  ELSE
                     var3D_cvs(:, i, j) = -rg_valmanq_io
                  END IF

               ELSE IF (choice_nivsed_out == 2) THEN
                  ! nk_nivsed_out layers are saved (from surface) - k=1 most deep layer
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     DO kniv = 1, nk_nivsed_out
                        k = ksma(i, j) - nk_nivsed_out + kniv
                        IF (k >= 1) THEN
                           var3D_cvs(kniv, i, j) = var3D(k, i, j)*unitmudbinv
                        ELSE
                           var3D_cvs(kniv, i, j) = -rg_valmanq_io
                        END IF
                     END DO
                  ELSE
                     var3D_cvs(:, i, j) = -rg_valmanq_io
                  END IF
               ELSE IF (choice_nivsed_out == 3) THEN
                  ! all layers till a max thickness given in paramustang.txt
                  ! last layer is the layer which the bottom level exceeds the maximum thickness
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     eptmp = 0.0_rsh
                     finkniv = 0
                     var3D_cvs(:, i, j) = 0.0_rsh
                     kniv = 1
                     epintbottom = 0.0_rsh
                     DO k = ksma(i, j), ksmi(i, j), -1
                        eptmp = eptmp + dzs(k, i, j)
                        IF (eptmp < epmax_nivsed_out) THEN
                           var3D_cvs(kniv, i, j) = var3D(k, i, j)*unitmudbinv
                           kniv = kniv + 1
                        ELSE
                           finkniv = 1
                           epintbottom = epintbottom + dzs(k, i, j)
                           IF (kniv <= nk_nivsed_out) THEN
                              var3D_cvs(kniv, i, j) = var3D_cvs(kniv, i, j) + var3D(k, i, j)*dzs(k, i, j)*unitmudbinv
                           END IF
                        END IF
                     END DO
                     IF (finkniv == 1) var3D_cvs(kniv, i, j) = var3D_cvs(kniv, i, j)/epintbottom
                  ELSE
                     var3D_cvs(:, i, j) = -rg_valmanq_io
                  END IF
               ELSE IF (choice_nivsed_out == 4) THEN
                  ! a fixed number af layers is saved whith constant et fixed thickness given in paramustang.txt
                  ! the last layer in addition integrates the results till the bottom sediment
                  IF (ksma(i, j) >= 1 .AND. ksma(i, j) /= INT(rg_valmanq_io)) THEN
                     eptmp1 = 0.0_rsh
                     eptmp = 0.0_rsh
                     cstmp = 0.0_rsh
                     kniv = 1
                     finkniv = 0
                     var3D_cvs(:, i, j) = -rg_valmanq_io
                     k = ksma(i, j)
                     DO WHILE (k >= ksdmin .and. finkniv == 0)
                        eptmp = eptmp + dzs(k, i, j)
                        IF (eptmp < ep_nivsed_outp1(kniv) .AND. kniv == nk_nivsed_out) THEN
                           var3D_cvs(kniv, i, j) = (cstmp + SUM(var3D(ksdmin:k, i, j)*dzs(ksdmin:k, i, j)*unitmudbinv)) &
                                                   /(SUM(dzs(ksdmin:k, i, j)) + eptmp - dzs(k, i, j))
                           finkniv = 1
                        ELSE
                           IF (eptmp <= ep_nivsed_outp1(kniv)) THEN
                              cstmp = cstmp + dzs(k, i, j)*var3D(k, i, j)*unitmudbinv
                              eptmp1 = eptmp
                           END IF
                           DO WHILE (eptmp > ep_nivsed_outp1(kniv) .and. finkniv == 0)
                              cstmp = cstmp + (ep_nivsed_outp1(kniv) - eptmp1)*var3D(k, i, j)*unitmudbinv
                              eptmp = eptmp - ep_nivsed_outp1(kniv)
                              IF (kniv < nk_nivsed_out) THEN
                                 var3D_cvs(kniv, i, j) = cstmp/(ep_nivsed_outp1(kniv))
                                 kniv = kniv + 1
                                 IF (eptmp > ep_nivsed_outp1(kniv)) THEN
                                    cstmp = 0.0_rsh
                                    eptmp1 = 0.0_rsh
                                 ELSE
                                    eptmp1 = eptmp
                                    cstmp = eptmp1*var3D(k, i, j)*unitmudbinv
                                 END IF
                              ELSE                                ! kniv=nk_nivsed_out
                                 IF (k == 1) THEN
                                    var3D_cvs(kniv, i, j) = var3D(k, i, j)*unitmudbinv
                                 ELSE
                                    var3D_cvs(kniv, i, j) = (cstmp + &
                                                             SUM(var3D(ksdmin:k - 1, i, j)*dzs(ksdmin:k - 1, i, j)*unitmudbinv)) &
                                                            /(eptmp + SUM(dzs(ksdmin:k - 1, i, j)))
                                 END IF
                                 finkniv = 1
                              END IF
                           END DO
                        END IF
                        k = k - 1
                     END DO
                     IF (k == 0 .AND. finkniv == 0 .AND. eptmp > 0.0_rsh) THEN
                        var3D_cvs(kniv, i, j) = var3D(1, i, j)*unitmudbinv
                        finkniv = 1
                     END IF
                  ELSE
                     var3D_cvs(:, i, j) = -rg_valmanq_io
                  END IF
               END IF
            END IF
         END DO
      END DO

   END SUBROUTINE sed_mustang_interpout_cvs
   !!==============================================================================

   SUBROUTINE sed_mustang_comp_z0sed(ifirst, ilast, jfirst, jlast)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_comp_z0sed ***
      !&E
      !&E ** Purpose : computes sediment roughness length z0sed in meter
      !&E               depending on sediment diameter
      !&E
      !&E ** Called by :  mustang_update
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)                                  :: ifirst, ilast, jfirst, jlast

   !! * Local declarations
      INTEGER        :: i, j, ksmax
      REAL(KIND=rsh) :: inv_csedtot ! 1/c_sedtot
      REAL(KIND=rsh) :: diamgravsan ! ponderation of diameter of gravel and sand from each sediment fraction
      REAL(KIND=rsh) :: z0gravsan ! application of nikuradse to obtain gravel+sand roughness
      REAL(KIND=rsh) :: fracgravsan ! fraction of gravel + sand
      REAL(KIND=rsh) :: fracmud ! fraction of mud
   !!---------------------------------------------------------------------------
   !! * Executable part

      z0sed(:, :) = z0sedbedrock ! no sediment
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            ksmax = ksma(i, j)
            IF (ksmax /= 0) THEN
               IF (c_sedtot(ksmax, i, j) > 0.0_rsh) THEN ! sediment presence
                  inv_csedtot = 1.0_rsh/c_sedtot(ksmax, i, j)

                  diamgravsan = SUM(cv_sed(igrav1:isand2, ksmax, i, j)* &
                                    diam_sed(igrav1:isand2))*inv_csedtot

                  ! Application of Nikurasde z0 = (d50/12)
                  z0gravsan = diamgravsan/12.0_rsh

                  fracmud = SUM(cv_sed(imud1:imud2, ksmax, i, j))*inv_csedtot
                  fracgravsan = SUM(cv_sed(igrav1:isand2, ksmax, i, j))*inv_csedtot

                  z0sed(i, j) = MAX(z0sedmin, z0gravsan*fracgravsan + z0sedmin*fracmud)
               END IF
            END IF
         END DO
      END DO

#ifdef MPI
      if (.not. l_tauskin_center) then
         call exchange_r2d_tile(ifirst, ilast, jfirst, jlast, z0sed(START_2D_ARRAY))
      end if
#endif

   END SUBROUTINE sed_mustang_comp_z0sed

   !!==============================================================================

   SUBROUTINE sed_mustang_comp_z0hydro(ifirst, ilast, jfirst, jlast, z0hydro)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_comp_z0hydro ***
      !&E
      !&E ** Purpose : computes hydrodynamical roughness length depending on sediment diameter
      !&E
      !&E ** Description : use arguments and common variable
      !&E
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E
      !&E  variables OUT:
      !&E         z0hydro : roughness length (m)
      !&E
      !&E
      !&E ** Called by :  mustang_initialize and mustang_update
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used

   !! * Arguments
      INTEGER, INTENT(IN)                                     :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(INOUT)   :: z0hydro

   !! * Local declarations
      INTEGER        :: i, j, k, iv
      REAL(KIND=rsh) :: diamsan, somsan, hsedz0, sommud
   !!---------------------------------------------------------------------------
   !! * Executable part

      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (ksma(i, j) .GT. ksmi(i, j)) THEN
               diamsan = 0.0_rsh
               somsan = 0.0_rsh
               hsedz0 = 0.0_rsh
               sommud = 0.0_rsh
               k = ksma(i, j)
               !  thickness of 1 cm for sand diameter evaluation( 1 cm superficial)
               DO WHILE (hsedz0 .LE. 0.01_rsh .AND. k .GT. (ksmi(i, j) + 1))
                  DO iv = isand1, isand2
                     somsan = somsan + cv_sed(iv, k, i, j)*dzs(k, i, j)
                     diamsan = diamsan + diam_sed(iv)*cv_sed(iv, k, i, j)*dzs(k, i, j)
                  END DO
                  DO iv = imud1, imud2
                     sommud = sommud + cv_sed(iv, k, i, j)*dzs(k, i, j)
                  END DO
                  hsedz0 = hsedz0 + dzs(k, i, j)
                  k = k - 1
               END DO
               IF (sommud/(somsan + sommud + epsilon_mustang) .LT. 0.3_rsh) THEN
                  diamsan = MAX(diamsan/(somsan + epsilon_mustang), diam_sed(isand2))
                  z0hydro(i, j) = coef_z0_coupl*diamsan
               ELSE
                  z0hydro(i, j) = z0_hydro_mud
               END IF
            ELSE
               z0hydro(i, j) = z0_hydro_bed
            END IF

         END DO
      END DO

   END SUBROUTINE sed_mustang_comp_z0hydro

   !!==============================================================================

   SUBROUTINE sed_mustang_depflx(ifirst, ilast, jfirst, jlast)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_depflx  ***
      !&E
      !&E ** Purpose : computes deposition flux trends  before advection computations
      !&E
      !&E ** Description : use arguments and common variable
      !&E
      !&E  arguments IN :
      !&E         loops  :ifirst,ilast,jfirst,jlast
      !&E
      !&E  variables OUT:
      !&E         flx_w2s : deposit trends (m/s) ranged in mustang_com
      !&E
      !&E  need to be know by hydrodynamic code:
      !&E         kmax=N  (known from substance_hydro_interface)
      !&E
      !&E  need to be know by code treated substance
      !&E         igrav2,isand2, nvpc, nvp, nv_adv :
      !&E         irkm_var_assoc (ivp)
      !&E         tocd(iv)
      !&E
      !&E ** Called by :  mustang_update
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used

   !! * Arguments
      INTEGER, INTENT(IN)  :: ifirst, ilast, jfirst, jlast

   !! * Local declarations
      INTEGER                          :: ivp, i, j
      REAL(KIND=rlg)                   :: tocdpe

   !!---------------------------------------------------------------------------
   !! * Executable part

      DO j = jfirst, jlast
      DO i = ifirst, ilast

         ! Separation of the loops because not necessarily the same unit for non constitutive variables
         ! no calculation for gravels now
         DO ivp = igrav2 + 1, nvpc
            IF (ivp .LE. isand2) THEN
               ! Sanford et Halka (1993), Winterwerp (2004), Dufois (2008)
               flx_w2s(ivp, i, j) = ws3_bottom_mustang(ivp, i, j)
            ELSE
               tocdpe = tocd(ivp) + 0.00001_rsh
               flx_w2s(ivp, i, j) = ws3_bottom_mustang(ivp, i, j) &
                                    *MAX(0.0_rsh, 1.0_rsh - (tauskin(i, j)/tocdpe)) &
                                    *tocd(ivp)/tocdpe
            END IF
         END DO
         DO ivp = nvpc + 1, nvp
            IF (irkm_var_assoc(ivp) > 0 .AND. irkm_var_assoc(ivp) < imud1) THEN
               ! substance sorbed on sand
               flx_w2s(ivp, i, j) = ws3_bottom_mustang(ivp, i, j)
            ELSE
               tocdpe = tocd(ivp) + 0.00001_rsh
               flx_w2s(ivp, i, j) = ws3_bottom_mustang(ivp, i, j) &
                                    *MAX(0.0_rsh, 1.0_rsh - (tauskin(i, j)/tocdpe)) &
                                    *tocd(ivp)/tocdpe
            END IF
            IF (irkm_var_assoc(ivp) > 0) THEN
               IF (flx_w2s(irkm_var_assoc(ivp), i, j) == 0.0_rsh) flx_w2s(ivp, i, j) = 0.0_rsh
            END IF
         END DO

      END DO
      END DO

   END SUBROUTINE sed_mustang_depflx

!!==============================================================================

   SUBROUTINE sed_mustang_sandconcextrap(ifirst, ilast, jfirst, jlast)
      ! Correct settling flux (flx_w2s) and horizontal flux factors (corflux,
      ! corfluy) for sand fractions, assuming a Rouse concentration profile.
      ! Called by : mustang_update

      INTEGER, INTENT(IN) :: ifirst, ilast, jfirst, jlast

      INTEGER, PARAMETER  :: nbcche = 20
      INTEGER             :: i, j, ivp, ivpp
      REAL(KIND=rsh)      :: altc1, extrap, rouse, som, einstein, alogaltc1sz0
      REAL(KIND=rsh), DIMENSION(1:nbcche + 1) :: hzi
      REAL(KIND=rsh), DIMENSION(1:nbcche + 1) :: hzi_2d

      corflux(:, :, :) = 1.0_rsh
      corfluy(:, :, :) = 1.0_rsh

      DO j = jfirst, jlast
      DO i = ifirst, ilast

         altc1 = alt_cw1(i, j)

         IF (altc1 > aref_sand .AND. & ! first layer above aref_sand
             htot(i, j) > h0fond .AND. & ! wet cell
             htot(i, j) > aref_sand .AND. & ! prevents h_total = aref in compute_rouse_correction
             z0sed(i, j) > 0.0_rsh .AND. & ! prevents Log(hzed/z0) blowing up
             altc1 > z0sed(i, j)) THEN       ! prevents alog_z = 0

            alogaltc1sz0 = LOG(altc1/z0sed(i, j))
            CALL build_rouse_grid(nbcche, epn_bottom_mustang(i, j), aref_sand, hzi)
            CALL build_rouse_grid(nbcche, htot(i, j), aref_sand, hzi_2d)

            DO ivp = isand1, isand2
               rouse = compute_rouse_number(ws3_bottom_mustang(ivp, i, j), ustarbot(i, j))

               IF (l_subs2D(ivp)) THEN
                  CALL integrate_rouse_profile(nbcche, rouse, hzi_2d, htot(i, j), z0sed(i, j), som, einstein)
                  rouse2D(ivp, i, j) = rouse
                  rouse2D_integral(ivp, i, j) = som
               ELSE
                  CALL integrate_rouse_profile(nbcche, rouse, hzi, htot(i, j), z0sed(i, j), som, einstein)
               END IF

               CALL compute_rouse_correction( &
                  l_subs2D(ivp), hzi(1), htot(i, j), aref_sand, alogaltc1sz0, rouse, som, einstein, &
                  extrap, corflux(ivp, i, j), corfluy(ivp, i, j))

               flx_w2s(ivp, i, j) = flx_w2s(ivp, i, j)*extrap

               DO ivpp = nvpc + 1, nvp
                  IF (irkm_var_assoc(ivpp) == ivp) flx_w2s(ivpp, i, j) = flx_w2s(ivpp, i, j)*extrap
               END DO

            END DO ! ivp on sand
         END IF ! test first layer above aref_sand, wet cell and prevent all floating point

      END DO ! j
      END DO ! i

   END SUBROUTINE sed_mustang_sandconcextrap

   PURE SUBROUTINE build_rouse_grid(nbcche, z_top, aref, hzi)
      ! Geometrically-refined grid from z_top down to aref.
      ! Spacing halves at each step; last point snapped to aref.
      ! z_top = epn_bottom_mustang(i,j) for 3D,  htot(i,j) for 2D.

      INTEGER, INTENT(IN)  :: nbcche
      REAL(KIND=rsh), INTENT(IN)  :: z_top
      REAL(KIND=rsh), INTENT(IN)  :: aref
      REAL(KIND=rsh), INTENT(OUT) :: hzi(1:nbcche + 1)
      INTEGER :: izz

      hzi(1) = z_top
      DO izz = 1, nbcche
         hzi(izz + 1) = hzi(izz) - (hzi(1) - aref)/2.0_rsh**izz
      END DO
      hzi(nbcche + 1) = aref

   END SUBROUTINE build_rouse_grid

   PURE FUNCTION compute_rouse_number(ws, ustar) RESULT(rouse)
      ! Rouse number Z = ws / (kappa * u*), piecewise fits (Julie Vareilles 2012).
      ! rouse1 = ws/u* drives regime selection (decreasing order):
      !   > 1.34          saltation cap  Z = 1.2
      !   [0.75, 1.34]    linear fit
      !   (0.10, 0.75)    beta correction: Z = rouse1 / (0.4*(1 + 2*rouse1²))
      !   <= 0.10          diffusive:      Z = rouse1 / kappa
      ! ustar = 0 (no turbulence) -> saltation cap by convention

      REAL(KIND=rsh), INTENT(IN) :: ws, ustar
      REAL(KIND=rsh)             :: rouse, rouse1

      IF (ustar <= 0.0_rsh) THEN
         rouse = 1.2_rsh
         RETURN
      END IF

      rouse1 = ws/ustar

      IF (rouse1 > 1.34_rsh) THEN; rouse = 1.2_rsh
      ELSEIF (rouse1 >= 0.75_rsh) THEN; rouse = 0.353_rsh*rouse1 + 0.727_rsh
      ELSEIF (rouse1 > 0.10_rsh) THEN; rouse = rouse1/(0.4_rsh + 0.8_rsh*rouse1**2)
      ELSE; rouse = rouse1/0.4_rsh
      END IF

   END FUNCTION compute_rouse_number

   PURE SUBROUTINE integrate_rouse_profile(nbcche, rouse, hzi, h_total, z0, som, einstein)
      ! Integrate normalised Rouse profile C(z)/C(aref) = ((h-z)/z)^rouse
      ! over the sub-layer grid hzi(:). Caller selects 3D or 2D grid.
      ! som     = integral of C(z)/C(aref) dz
      ! einstein = integral of C(z)/C(aref) * log(z/z0) dz

      INTEGER, INTENT(IN)  :: nbcche
      REAL(KIND=rsh), INTENT(IN)  :: rouse, hzi(1:nbcche + 1), h_total, z0
      REAL(KIND=rsh), INTENT(OUT) :: som, einstein
      INTEGER        :: izz
      REAL(KIND=rsh) :: hzed, dzcche, pval

      som = 0.0_rsh
      einstein = 0.0_rsh
      DO izz = 1, nbcche
         hzed = 0.5_rsh*(hzi(izz) + hzi(izz + 1))
         dzcche = hzi(izz) - hzi(izz + 1)
         pval = ((h_total - hzed)/hzed)**rouse
         som = som + dzcche*pval
         einstein = einstein + dzcche*pval*LOG(hzed/z0)
      END DO

   END SUBROUTINE integrate_rouse_profile

   PURE SUBROUTINE compute_rouse_correction( &
      is_2d, z_first, h_total, aref, alog_z, rouse, som, einstein, &
      extrap, corflux, corfluy)
      ! Normalise integrals to aref_sand, compute extrap and corflux/y,
      !   3D : extrap = (z_first - aref) / som_n
      !   2D : extrap = z_first/h_total * (h_total - aref) / som_n
      !   corflux = corfluy = (einstein_n / som_n) / alog_z

      LOGICAL, INTENT(IN)    :: is_2d
      REAL(KIND=rsh), INTENT(IN)    :: z_first, h_total, aref, alog_z, rouse, som, einstein
      REAL(KIND=rsh), INTENT(OUT)   :: extrap, corflux, corfluy
      REAL(KIND=rsh) :: asmr, som_n, einstein_n

      asmr = (aref/(h_total - aref))**rouse
      som_n = som*asmr
      einstein_n = einstein*asmr

      IF (is_2d) THEN
         extrap = z_first/h_total*(h_total - aref)/som_n
      ELSE
         extrap = (z_first - aref)/som_n
      END IF

      corflux = (einstein_n/som_n)/alog_z
      corfluy = corflux

   END SUBROUTINE compute_rouse_correction

   PURE SUBROUTINE mustang_reconstruct_rouse2D_profile(istr, iend, jstr, jend, N, &
                                                       rouse, integral, &
                                                       t_bottom, z_w, z_r, workr)
      ! Reconstruct the vertical Rouse concentration profile from the
      ! bottom-layer concentration (t_bottom) and the pre-computed Rouse
      ! number and depth integral.
      ! If integral <= 0 the profile is set to zero (degenerate cell).
      ! Loop bounds (istr:iend, jstr:jend) are passed explicitly

      INTEGER, INTENT(IN)  :: istr, iend, jstr, jend, N
      REAL(KIND=rsh), INTENT(IN)  :: rouse(istr:iend, jstr:jend)
      REAL(KIND=rsh), INTENT(IN)  :: integral(istr:iend, jstr:jend)
      REAL(KIND=rsh), INTENT(IN)  :: t_bottom(istr:iend, jstr:jend)
      REAL(KIND=rsh), INTENT(IN)  :: z_w(istr:iend, jstr:jend, 0:N)
      REAL(KIND=rsh), INTENT(IN)  :: z_r(istr:iend, jstr:jend, 1:N)
      REAL(KIND=rsh), INTENT(OUT) :: workr(istr:iend, jstr:jend, 1:N)

      INTEGER        :: i, j, k
      REAL(KIND=rsh) :: dz_bottom, rouse_profile_val

      DO j = jstr, jend
      DO i = istr, iend
         IF (integral(i, j) > 0.0_rsh) THEN
            dz_bottom = z_w(i, j, 1) - z_w(i, j, 0)
            DO k = 1, N
               rouse_profile_val = ((z_w(i, j, N) - z_r(i, j, k)) &
                                    /(z_r(i, j, k) - z_w(i, j, 0)))**rouse(i, j)
               workr(i, j, k) = t_bottom(i, j)*dz_bottom &
                                *rouse_profile_val/integral(i, j)
            END DO
         ELSE
            workr(i, j, :) = 0.0_rsh
         END IF
      END DO
      END DO

   END SUBROUTINE mustang_reconstruct_rouse2D_profile

!!==============================================================================

   SUBROUTINE mustang_comp_diamgravsan(cv_sed_kij, diamgravsan, somgravsan)

      !&E--------------------------------------------------------------------------
      !&E                 ***  SUBROUTINE mustang_comp_diamgravsan  ***
      !&E
      !&E ** Purpose : mean diameter of the gravel+sand fraction present in a
      !&E              layer, weighted by concentration - factored out of 3
      !&E              identical (or near-identical) copies
      !&E
      !&E--------------------------------------------------------------------------

      REAL(KIND=rsh), DIMENSION(-1:nv_tot), INTENT(IN) :: cv_sed_kij
      REAL(KIND=rsh), INTENT(OUT) :: diamgravsan, somgravsan

      INTEGER :: iv

      diamgravsan = 0.0_rsh
      somgravsan = 0.0_rsh
      DO iv = igrav1, isand2
         diamgravsan = diamgravsan + diam_sed(iv)*cv_sed_kij(iv)
         somgravsan = somgravsan + cv_sed_kij(iv)
      END DO

      IF (isand2 > 0 .AND. somgravsan > 0.0_rsh) THEN
         diamgravsan = MAX(diamgravsan/(somgravsan + epsilon_mustang), diam_sed(isand2))
      END IF

   END SUBROUTINE mustang_comp_diamgravsan

!!==============================================================================

   REAL(KIND=rsh) FUNCTION mustang_comp_frmudcr1(diam, mult) RESULT(frmudcr)

      !&E--------------------------------------------------------------------------
      !&E                 ***  FUNCTION mustang_comp_frmudcr1  ***
      !&E
      !&E ** Purpose : critical mud fraction under which the behaviour is purely
      !&E              sandy, from a representative gravel/sand diameter - factored
      !&E              out of 4 near-identical copies (frmudcr1, frmudcr_dep,
      !&E              frmudcr_fusion x2)
      !&E
      !&E ** Description : mult (default 1.0) is applied before the final MIN
      !&E              against frmudcr2, matching how the fusion variant already
      !&E              applies fusion_para_activlayer
      !&E
      !&E--------------------------------------------------------------------------

      REAL(KIND=rsh), INTENT(IN)           :: diam
      REAL(KIND=rsh), INTENT(IN), OPTIONAL  :: mult
      REAL(KIND=rsh) :: mult_

      mult_ = 1.0_rsh
      IF (PRESENT(mult)) mult_ = mult

      IF (l_frmudcr1_uni) THEN
         frmudcr = MIN(mult_*frmudcr1_uni, frmudcr2)
      ELSE
         frmudcr = MIN(mult_*coef_frmudcr1*diam, frmudcr2)
      END IF

   END FUNCTION mustang_comp_frmudcr1

!!==============================================================================

   SUBROUTINE sed_mustang_erosion(ifirst, ilast, jfirst, jlast, dtinv, &
                                  ubar, vbar, dt_true)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_erosion ***
      !&E
      !&E ** Purpose : per-cell setup shared by both erosion algorithms (crel_mud,
      !&E              output-diagnostic zeroing, lateral erosion), then dispatches
      !&E              each retry pass, by l_erosion_by_class (namsedim_erosion)
      !&E              and - when l_erosion_by_class - a fresh per-pass cohesion
      !&E              test, to one of two peer algorithms:
      !&E              sed_mustang_erosion_byclass (non-cohesive, class by class)
      !&E              or sed_mustang_erosion_mixture (cohesive, or whenever
      !&E              .NOT. l_erosion_by_class - erodes the layer as one mixture)
      !&E--------------------------------------------------------------------------
   !! * Modules used
      USE mustang_erolat, ONLY: lateral_erosion_get, lateral_erosion_type

      INTEGER, INTENT(IN)                        :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), INTENT(IN)                  :: dtinv
      REAL(KIND=rlg), INTENT(IN)                  :: dt_true  ! =halfdt in MARS
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: ubar
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: vbar

   !! * Local declarations
      INTEGER        :: i, j, k, iv, ksmax, isplit
      REAL(KIND=rsh) :: sommud, cvolgrvsan, niter_ero_noncoh, niter_ero_coh, dt1
      REAL(KIND=rsh) :: diamgravsan, somgravsan, frmudcr1
      LOGICAL        :: l_continue_erod
      TYPE(lateral_erosion_type) :: erolat_res

   !!---------------------------------------------------------------------------
   !! * Executable part

      DO j = jfirst, jlast
         DO i = ifirst, ilast

            flx_s2w(-1:nv_adv, i, j) = 0.0_rsh

            DO k = ksmi(i, j), ksma(i, j)
               sommud = 0.0_rsh
               DO iv = imud1, imud2
                  sommud = sommud + cv_sed(iv, k, i, j)
               END DO
               cvolgrvsan = 0.0_rsh
               DO iv = igrav1, isand2
                  cvolgrvsan = cvolgrvsan + cv_sed(iv, k, i, j)/ros(iv)
               END DO
               crel_mud(k, i, j) = sommud/(1.0_rsh - cvolgrvsan)
            END DO

            IF (l_outsed_toce) var2D_toce(:, i, j) = 0.0_rsh
            IF (l_outsed_dzs_ksmax) var2D_dzs_ksmax(i, j) = 0.0_rsh
            IF (l_outsed_theoric_active_layer) var2D_theoric_active_layer(i, j) = 0.0_rsh
            IF (l_outsed_pephm_fcor) var2D_pephm_fcor(:, i, j) = 0.0_rsh
            IF (l_outsed_frmudsup) var2D_frmudsup(i, j) = sommud/(c_sedtot(ksma(i, j), i, j) + epsi30_mustang) ! frmudsup last sommud computed in k=ksma(i,j)
            IF (l_outsed_fsusp) var2D_fsusp(:, i, j) = 0.0_rsh

            IF (l_erolat) THEN
               ! compute needed variables for erolat outside the retry loop
               CALL lateral_erosion_get(htot(i, j), &
                                        htot(i + 1, j), htot(i - 1, j), &
                                        htot(i, j - 1), htot(i, j + 1), &
                                        surf_cell(i, j), &
                                        surf_cell(i + 1, j), surf_cell(i - 1, j), &
                                        surf_cell(i, j - 1), surf_cell(i, j + 1), &
                                        (vbar(i + 1, j, knew) + vbar(i + 1, j + 1, knew))/2.0_rsh, &
                                        (vbar(i - 1, j, knew) + vbar(i - 1, j + 1, knew))/2.0_rsh, &
                                        (ubar(i, j - 1, knew) + ubar(i + 1, j - 1, knew))/2.0_rsh, &
                                        (ubar(i, j + 1, knew) + ubar(i + 1, j + 1, knew))/2.0_rsh, &
                                        erolat_res)
            END IF

            ksmax = ksma(i, j)

            niter_ero_noncoh = 0.0_rsh
            niter_ero_coh = 0.0_rsh

            IF (ksmax .GE. ksmi(i, j)) THEN  ! the ksmi layer is erodable too (see the per-call
               ! ksmax.GT.ksmi guards below for the active-layer-
               ! fusion / small-mass-fusion helpers, which need a
               ! layer below ksmax and are skipped once ksmax=ksmi)

               dt1 = REAL(dt_true, rsh)

               l_continue_erod = .TRUE.
               DO WHILE (l_continue_erod)

                  IF (l_erosion_by_class) THEN
                     ! cohesion depends on the current ksmax composition, which
                     ! erosion changes every pass, so this is re-tested fresh here
                     ! each time rather than once before the loop
                     CALL mustang_comp_diamgravsan(cv_sed(:, ksmax, i, j), diamgravsan, somgravsan)
                     frmudcr1 = mustang_comp_frmudcr1(diamgravsan)
                     l_isitcohesive(i, j) = isitcohesive(cv_sed(:, ksmax, i, j), frmudcr1)
                  END IF

                  IF (l_erosion_by_class .AND. .NOT. l_isitcohesive(i, j)) THEN
                     CALL sed_mustang_erosion_byclass(i, j, erolat_res, dtinv, ubar, vbar, &
                                                      ksmax, dt1, l_continue_erod, &
                                                      niter_ero_noncoh)
                  ELSE
                     CALL sed_mustang_erosion_mixture(i, j, erolat_res, dtinv, &
                                                      ksmax, dt1, l_continue_erod, niter_ero_coh)
                  END IF

               END DO  ! end of l_continue_erod retry loop

            END IF       ! fin test ksmax > ksmi(i,j)

            ! to find an erosion flux in .../m2/s (for particulates only):
            DO iv = 1, nv_use ! nv_use=nvp
               flx_s2w(iv, i, j) = flx_s2w(iv, i, j)*dtinv
            END DO

            !==============================================

            IF (l_diss_insed) THEN
               ! for dissolved variable in pore waters
               ! add water-to-sediment flux explicitly treated with the sediment-to-water flux also explicitly treated
               !   for dissolved variables, we add the diffusive flux to the interface
               !    and the flux which results from the expulsion of interstitial water by consolidation:
               DO iv = nvp + 1, nv_adv
                  flx_s2w(iv, i, j) = (flx_s2w(iv, i, j) - flx_w2s(iv, i, j) + fluconsol(iv, i, j) - fludif(iv, i, j))*dtinv
                  ! Modif Martin : no water fluxes coded yet in CROCO ! => generates conservativity problems
                  !                for dissolved subs
                  !  => removal of all substances fluxes linked to erosion and consolidation,
                  !     we keep only diffusion
                  IF (htot(i, j) .GT. h0fond) THEN
                     flx_s2w(iv, i, j) = -fludif(iv, i, j)*dtinv
                  ELSE
                     flx_s2w(iv, i, j) = 0.0_rsh
                  END IF
               END DO

               DO iv = -1, 0
                  flx_s2w(iv, i, j) = (flx_s2w(iv, i, j) - flx_w2s(iv, i, j) + fluconsol(iv, i, j) - fludif(iv, i, j))*dtinv
                  ! Modif Martin : no water fluxes coded yet in CROCO ! => generates conservativity problems
                  flx_s2w(iv, i, j) = 0.0_rsh
               END DO
            END IF

            ! surface-layer thickness control: unified from the 3 near-identical
            ! copies this used to have (BYCLASS non-cohesive/cohesive, BYMIXTURE),
            ! which differed in threshold (5 vs 2*dzsmin), whether poro_mud/crel_mud
            ! were propagated to ksmax+1, and whether split/adjust were mutually
            ! exclusive - all resolved explicitly, not just merged as-is
            IF (l_splitlayersurf) THEN
          !! Splitting surface layers if too thick
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               isplit = 0
               DO k = ksmax, ksmax - nlayer_surf_sed + 1, -1
                  IF (k > ksmi(i, j)) THEN
                     IF (dzs(k, i, j) > dzsmax(i, j) + 5.0_rsh*dzsmin) isplit = 1
                  END IF
               END DO
               IF (isplit == 1) then
                  CALL sed_mustang_split_surflayer(i, j, ksmax)
               END IF
            ELSE
               ! to avoid increasing the thickness of the surface layer
               IF (ksmax .LT. ksdmax .AND. ksmax > ksmi(i, j)) THEN
                  IF (dzs(ksmax, i, j) > dzsmax(i, j) + 5.0_rsh*dzsmin) THEN
                     dzs(ksmax + 1, i, j) = MIN(dzs(ksmax, i, j) - dzsmax(i, j), dzsmax(i, j))
                     dzs(ksmax, i, j) = dzs(ksmax, i, j) - dzs(ksmax + 1, i, j)
                     poro(ksmax + 1, i, j) = poro(ksmax, i, j)
                     poro_mud(ksmax + 1, i, j) = poro_mud(ksmax, i, j)
                     crel_mud(ksmax + 1, i, j) = crel_mud(ksmax, i, j)
                     cv_sed(:, ksmax + 1, i, j) = cv_sed(:, ksmax, i, j)
                     c_sedtot(ksmax + 1, i, j) = c_sedtot(ksmax, i, j)
                     ksmax = ksmax + 1
                  END IF
               END IF
            END IF

            ksma(i, j) = ksmax
            dzs(ksmax + 1:ksdmax, i, j) = 0.0_rsh
            poro(ksmax + 1:ksdmax, i, j) = 0.0_rsh

            ! Stats on non-coh/coh erosion iterations during halfdt
            IF (l_outsed_ero_details) THEN
               var2D_niter_ero(i, j) = niter_ero_noncoh + niter_ero_coh           ! niter_ero
               var2D_pct_iter_noncoh(i, j) = niter_ero_noncoh/(var2D_niter_ero(i, j) + epsilon_mustang) ! pct_iter_noncoh
               var2D_pct_iter_coh(i, j) = niter_ero_coh/(var2D_niter_ero(i, j) + epsilon_mustang)    !pct_iter_coh
            END IF

         END DO
      END DO

   END SUBROUTINE sed_mustang_erosion

!!==============================================================================

   SUBROUTINE sed_mustang_erosion_byclass(i, j, erolat_res, dtinv, ubar, vbar, &
                                          ksmax, dt1, l_continue_erod, &
                                          niter_ero_noncoh)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_erosion_byclass (former "V2")  ***
      !&E
      !&E ** Purpose : computes one erosion retry-pass for cell (i,j), eroding the
      !&E              ksmax layer class by class (+ bedload, not operational)
      !&E              (version B. Mengual et P. Le Hir). Only called by the
      !&E              dispatcher, sed_mustang_erosion, when l_erosion_by_class
      !&E              and the layer just tested non-cohesive; the cohesive case
      !&E              is its peer, sed_mustang_erosion_mixture, not this routine
      !&E              - the retry loop itself lives in the caller
      !&E
      !&E ** Description :
      !&E       arguments IN :
      !&E          i,j : cell location
      !&E          erolat_res : lateral erosion result, precomputed by the caller
      !&E          dtinv : 1/dt
      !&E          u,v :   ubar, vbar
      !&E       arguments INOUT :
      !&E          ksmax, dt1 : retry-pass state, persists across passes in the caller
      !&E          niter_ero_noncoh : non-cohesive-regime iteration counter,
      !&E                          accumulated across passes in the caller
      !&E       arguments OUT :
      !&E          l_continue_erod : set .true. if another pass is needed
      !&E
      !&E     variables OUT :
      !&E          flx_s2w : concentration flux sediment to water
      !&E          phieau_s2w : water flux  sediment to water
      !&E          the sediment has been remodelled
      !&E          cv_sed, dzs, ksma, poro have changed
      !&E          flx_bx, flx_by : bedload fluxes
      !&E
      !&E
      !&E ** Called by :  sed_mustang_erosion
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used

      USE mustang_erolat, ONLY: lateral_erosion_compute, &
                                 lateral_erosion_saveflx, lateral_erosion_saveflx_IWS, &
                                 lateral_erosion_type

      INTEGER, INTENT(IN)                        :: i, j
      TYPE(lateral_erosion_type), INTENT(INOUT)      :: erolat_res
      REAL(KIND=rsh), INTENT(IN)                  :: dtinv
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: ubar
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: vbar
      INTEGER, INTENT(INOUT)                      :: ksmax
      REAL(KIND=rsh), INTENT(INOUT)               :: dt1
      LOGICAL, INTENT(OUT)                        :: l_continue_erod
      REAL(KIND=rsh), INTENT(INOUT)                :: niter_ero_noncoh

   !! * Local declarations
      INTEGER        ::  iv, ksup, ksmaxa
      REAL(KIND=rsh) ::  toce, phieau_ero_ij, xeros, excespowr
      REAL(KIND=rsh) :: cv_sed_tot, dzs_activelayer_ij, &
                        dt_ero_max, dts2, isthere_erosion
      REAL(KIND=rsh) :: dzs_ini, poro_ini
      REAL(KIND=rsh), DIMENSION(1:nvp) :: sed_eros_flx_class_by_class, dt_ero
      REAL(KIND=rsh), DIMENSION(1:nvp) :: flx_bxij, flx_byij
      REAL(KIND=rsh), DIMENSION(-1:nv_tot) :: cv_sed_ini
      REAL(KIND=rsh), DIMENSION(-1:nv_adv)  ::  flx_s2w_eroij

   !!---------------------------------------------------------------------------
   !! * Executable part

      l_continue_erod = .FALSE.

      phieau_ero_ij = 0.0_rsh
      flx_s2w_eroij(:) = 0.0_rsh

      niter_ero_noncoh = niter_ero_noncoh + 1.0_rsh

      CALL sed_mustang_comp_tocr_mixsed(ksmax, i, j, xeros, excespowr, toce)

      IF (tauskin(i, j) .GT. toce) THEN

         ! active-layer fusion needs a layer below ksmax to merge into;
         ! when ksmax has already been eroded down to the floor layer
         ! ksmi, there is nothing below it to fuse with, so skip fusion
         ! and erode the ksmi layer itself directly below
         IF (ksmax .GT. ksmi(i, j)) THEN
            ! IN : i,j,ksmax / OUT : active layer: updates of ksmax, dzs, cv_sed, c_sedtot, poro
            CALL mustang_manage_active_layer(i, j, ksmax &
                                             , flx_s2w_eroij &
                                             , phieau_ero_ij &
                                             )
         END IF

      END IF

      ksmaxa = ksmax ! needs to be memorised
      poro_ini = poro(ksmax, i, j)
      dzs_ini = dzs(ksmax, i, j)
      cv_sed_ini(:) = cv_sed(:, ksmax, i, j)

      IF (l_bedload) THEN
         ! IN : i,j,ksmax / OUT : flx_bxij,flx_byij (bedload Flux in kg/m/s)
         CALL mustang_eval_bedload(i, j, ksmax, flx_bxij, flx_byij)
      ELSE
         flx_bxij(:) = 0.0_rsh
         flx_byij(:) = 0.0_rsh
      END IF

      ! On calcule un flux derosion pour chaque classe (en kg/m2/s)
      ! IN : i,j,ksmax / OUT : sed_eros_flx_class_by_class(iv)

      CALL mustang_comp_eros_flx_indep(i, j, ksmax, &
                                       om_r, on_r, flx_bxij, flx_byij, &
                                       ubar, vbar, &
                                       sed_eros_flx_class_by_class)

      IF (l_erolat) THEN
         CALL lateral_erosion_compute(toce, erolat_res)
         DO iv = 1, nvp
            sed_eros_flx_class_by_class(iv) = &
               sed_eros_flx_class_by_class(iv) + &
               erolat_res%ero*cv_sed(iv, ksmax, i, j)/c_sedtot(ksmax, i, j)*MF
         END DO
      END IF

      ! IN : i,j,dt1
      ! INOUT : ksmax,flx_bxij,flx_byij,sed_eros_flx_class_by_class
                        !!! Attention [flx_bxij,flx_byij] IN : kg/m/s --> OUT : kg
      !             [sed_eros_flx_class_by_class] IN : kg/m2/s --> OUT : kg
      ! OUT : dt_ero
      !       update dzs, cv_sed, c_sedtot, and poro in the ksmax (potentially changed) layer after erosion

      ! on ne fait rien si aucune variable particulaire constitutive ne bouge
      !  mais probleme pour les variables particulaires non constitutives non associees
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!?????????????????????????????????
      isthere_erosion = sum(flx_bxij(1:nvpc)) + sum(flx_byij(1:nvpc)) + sum(sed_eros_flx_class_by_class(1:nvpc))
      IF (isthere_erosion .NE. 0._rsh) THEN
         CALL mustang_borne_and_apply_erosion_tot(i, j, ksmax, flx_bxij, flx_byij, &
                                                  flx_s2w_eroij, &
                                                  phieau_ero_ij, &
                                                  sed_eros_flx_class_by_class, dt1, dt_ero)

                !!  ==> erosion of one layer or elimination of the entire layer

         DO iv = 1, nvp
            flx_s2w_eroij(iv) = (sed_eros_flx_class_by_class(iv)/surf_cell(i, j))/MF
                  !! warning, unit of sed_eros_flx_class_by_class change in mustang_borne_and_apply_erosion_tot !!!
         END DO

         ! memorisation of lateral erosion for dry cell
         IF (l_erolat) THEN
            CALL lateral_erosion_saveflx(erolat_res, flx_s2w_eroij(:) &
                                         , flx_s2w_corip1(:, i, j), flx_s2w_corim1(:, i, j) &
                                         , flx_s2w_corjm1(:, i, j), flx_s2w_corjp1(:, i, j) &
                                         )
            IF (l_fluxwat_IWS) THEN
               CALL lateral_erosion_saveflx_IWS(erolat_res, phieau_ero_ij &
                                                , phieau_s2w_corip1(i, j) &
                                                , phieau_s2w_corim1(i, j) &
                                                , phieau_s2w_corjm1(i, j) &
                                                , phieau_s2w_corjp1(i, j) &
                                                )
            END IF
         END IF

         flx_s2w(:, i, j) = flx_s2w(:, i, j) + flx_s2w_eroij(:)
         IF (l_fluxwat_IWS) THEN
            phieau_s2w(i, j) = phieau_s2w(i, j) + phieau_ero_ij
         END IF
         IF (l_diss_insed) THEN
            flx_s2w(-1:0, i, j) = flx_s2w(-1:0, i, j) + flx_s2w_eroij(-1:0)
            flx_s2w(nvp + 1:nv_adv, i, j) = flx_s2w(nvp + 1:nv_adv, i, j) + flx_s2w_eroij(nvp + 1:nv_adv)
         END IF

         IF (l_bedload) THEN
            DO iv = 1, nvp
               flx_bx(iv, i, j) = flx_bx(iv, i, j) + flx_bxij(iv)/MF ! in kg
               flx_by(iv, i, j) = flx_by(iv, i, j) + flx_byij(iv)/MF
               IF (l_outsed_bedload) THEN
                  var2D_flx_bx(iv, i, j) = flx_bx(iv, i, j)
                  var2D_flx_by(iv, i, j) = flx_by(iv, i, j)
               END IF
            END DO
         END IF

         dt_ero_max = maxval(dt_ero)

         ! Output: cumulated time (in hours) elapsed in non cohesive regime
         IF (l_outsed_ero_details) var2D_tero_noncoh(i, j) = var2D_tero_noncoh(i, j) + (dt_ero_max/3600.0_rsh)  !tero_non_coh

         dt1 = dt1 - dt_ero_max

         IF (dt1 .GT. 0.0_rsh .AND. dt_ero_max .GT. 0.0_rsh .AND. ksmax .GE. ksmi(i, j)) THEN
            ! Time is not consumed CONTINUE EROSION
            l_continue_erod = .TRUE.
         END IF

         !END IF ! IF(tauskin(i,j).GT.toce)

      END IF  ! no erosion (non cohesive sediment)

      ! version V2
   END SUBROUTINE sed_mustang_erosion_byclass

   !!==============================================================================
   SUBROUTINE sed_mustang_erosion_mixture(i, j, erolat_res, dtinv, &
                                          ksmax, dt1, l_continue_erod, niter_ero_coh)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_erosion_mixture ***
      !&E
      !&E ** Purpose : computes one erosion retry-pass for cell (i,j), eroding the
      !&E              ksmax layer as a single sand/mud/gravel mixture rather than
      !&E              class by class; the retry loop itself lives in the caller.
      !&E              Shared by the two contexts that used to duplicate this
      !&E              logic: sed_mustang_erosion_byclass's cohesive case (CASE 2)
      !&E              and the whole of what used to be the separate
      !&E              sed_mustang_erosion_BYMIXTURE (former "V1") subroutine,
      !&E              called directly by sed_mustang_erosion when
      !&E              .NOT. l_erosion_by_class
      !&E
      !&E ** Description :
      !&E       arguments IN :
      !&E          i,j : cell location
      !&E          erolat_res : lateral erosion result, precomputed by the caller
      !&E          dtinv : 1/dt
      !&E       arguments INOUT :
      !&E          ksmax, dt1 : retry-pass state, persists across passes in the caller
      !&E          niter_ero_coh : cohesive-regime iteration counter, accumulated
      !&E                          across passes in the caller
      !&E       arguments OUT :
      !&E          l_continue_erod : set .true. if another pass is needed
      !&E
      !&E     variables OUT :
      !&E          flx_s2w : concentration flux sediment to water
      !&E          phieau_s2w : water flux  sediment to water
      !&E          the sediment has been remodelled
      !&E          cv_sed, dzs, ksma, poro have changed
      !&E
      !&E
      !&E ** Called by :  sed_mustang_erosion, sed_mustang_erosion_byclass
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
      USE mustang_erolat, ONLY: lateral_erosion_compute, &
                                 lateral_erosion_saveflx, lateral_erosion_saveflx_IWS, &
                                 lateral_erosion_type

      INTEGER, INTENT(IN)                        :: i, j
      TYPE(lateral_erosion_type), INTENT(INOUT)      :: erolat_res
      REAL(KIND=rsh), INTENT(IN)                  :: dtinv
      INTEGER, INTENT(INOUT)                      :: ksmax
      REAL(KIND=rsh), INTENT(INOUT)               :: dt1
      LOGICAL, INTENT(OUT)                        :: l_continue_erod
      REAL(KIND=rsh), INTENT(INOUT)                :: niter_ero_coh

   !! * Local declarations
      INTEGER        ::  iv, ksup
      LOGICAL        ::  fusion
      REAL(KIND=rsh) ::  toce, cvolgrv, csanmud, phieau_ero_ij, &
                        erodab, ero, erosi, ddzs, dzsa, dflx_s2w, &
                        volerod, poroa, &
                        xeros, sed_eros_flx, excespowr
      REAL(KIND=rsh) :: mass_tot, porowater1, porowater_new
      REAL(KIND=rsh), DIMENSION(1:nvpc) :: frac_sed
      REAL(KIND=rsh), DIMENSION(1:nvp)  :: mass_sed
! because of lateral erosion, it is necessary to keep in memory the accumulated eroded fluxes
      REAL(KIND=rsh), DIMENSION(-1:nv_adv)  ::  flx_s2w_eroij

   !!---------------------------------------------------------------------------
   !! * Executable part

      l_continue_erod = .FALSE.

      phieau_ero_ij = 0.0_rsh
      flx_s2w_eroij(:) = 0.0_rsh

      CALL sed_mustang_comp_tocr_mixsed(ksmax, i, j, xeros, excespowr, toce)

      IF (l_outsed_toce) var2D_toce(:, i, j) = toce

      cvolgrv = 0.0_rsh
      DO iv = igrav1, igrav2
         cvolgrv = cvolgrv + cv_sed(iv, ksmax, i, j)/ros(iv)
      END DO
      csanmud = 0.0_rsh
      DO iv = igrav2 + 1, nvpc
         csanmud = csanmud + cv_sed(iv, ksmax, i, j)
      END DO
      erodab = csanmud*dzs(ksmax, i, j)
      ero = 0.0_rsh

      IF (htot(i, j) .GT. h0fond) THEN
         IF (tauskin(i, j) .GT. toce) THEN
            CALL sed_mustang_comp_eros_flx(tauskin(i, j), toce, excespowr, xeros, sed_eros_flx)
            ero = sed_eros_flx
         END IF ! tauskin(i, j) .GT. toce
      END IF
      IF (l_erolat) THEN
         CALL lateral_erosion_compute(toce, erolat_res)
         ero = ero + erolat_res%ero
      END IF

      erosi = MF*dt1*ero

      IF (erosi > 0.0_rsh) THEN

         niter_ero_coh = niter_ero_coh + 1.0_rsh
         dzsa = dzs(ksmax, i, j)
         poroa = poro(ksmax, i, j)
         IF (erosi .LE. erodab) THEN

            ! Output: cumulated time (in hours) elapsed in cohesive regime
            ! --> in this case, all sand/mud sediments can be eroded within dt1
            IF (l_outsed_ero_details) var2D_tero_coh(i, j) = var2D_tero_coh(i, j) + (dt1/3600.0_rsh)  ! tero_coh

            ddzs = erosi/csanmud

            DO iv = igrav1, igrav2
               mass_sed(iv) = cv_sed(iv, ksmax, i, j)*dzsa
            END DO

            DO iv = igrav2 + 1, nv_use ! nv_use=nvp
               dflx_s2w = ddzs*cv_sed(iv, ksmax, i, j)
               flx_s2w_eroij(iv) = flx_s2w_eroij(iv) + dflx_s2w/MF
               mass_sed(iv) = (cv_sed(iv, ksmax, i, j)*dzsa) - dflx_s2w
            END DO

            mass_tot = 0.0_rsh
            DO iv = 1, nvpc
               mass_tot = mass_tot + mass_sed(iv)
            END DO

            IF (mass_tot .GT. 0.0_rsh) THEN

               DO iv = 1, imud2
                  frac_sed(iv) = mass_sed(iv)/mass_tot
               END DO

               CALL mustang_porosity(frac_sed, poro_mud(ksmax, i, j), crel_mud(ksmax, i, j), &
                                     mass_tot, dzsa, ddzs, cvolgrv, mass_sed(1:nvpc), &
                                     poro(ksmax, i, j), dzs(ksmax, i, j))

               IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                  porowater_new = poro(ksmax, i, j)*dzs(ksmax, i, j)
                  porowater1 = dzsa*poroa
                  CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 3, &
                                                    phieau_ero_ij=phieau_ero_ij, &
                                                    flx_s2w_eroij=flx_s2w_eroij, &
                                                    porowater1=porowater1, &
                                                    cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j), &
                                                    porowater_new=porowater_new)
               END IF

               ! when ksmax is the floor layer ksmi, there is no layer below
               ! to merge the small residual mass into - accept the
               ! thin layer as-is instead of calling the small-mass fusion
               IF (dzs(ksmax, i, j) .GT. dzsmin .OR. ksmax .EQ. ksmi(i, j)) THEN

                  DO iv = 1, nvp
                     cv_sed(iv, ksmax, i, j) = mass_sed(iv)/dzs(ksmax, i, j)
                  END DO
                  c_sedtot(ksmax, i, j) = mass_tot/dzs(ksmax, i, j)

               ELSE  ! dzs<=dzsmin

                  CALL mustang_manage_small_mass_in_ksmax(i, j, ksmax, &
                                                          phieau_ero_ij, flx_s2w_eroij, &
                                                          mass_sed)
                  ! dissolved concentrations and fluxes are updated during fusion in routine mustang_manage_small_mass_in_ksmax

               END IF

            ELSE  ! mass_tot<=0

               IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                  porowater1 = dzsa*poroa
                  CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 1, &
                                                    phieau_ero_ij=phieau_ero_ij, &
                                                    flx_s2w_eroij=flx_s2w_eroij, &
                                                    porowater1=porowater1, &
                                                    cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j))
               END IF
               dzs(ksmax, i, j) = 0.0_rsh
               cv_sed(:, ksmax, i, j) = 0.0_rsh
               c_sedtot(ksmax, i, j) = 0.0_rsh
               poro(ksmax, i, j) = 0.0_rsh
               poro_mud(ksmax, i, j) = 0.0_rsh
               crel_mud(ksmax, i, j) = 0.0_rsh

               ksmax = ksmax - 1

            END IF

            ! memorisation of lateral erosion for dry cell
            IF (l_erolat) THEN
               CALL lateral_erosion_saveflx(erolat_res, flx_s2w_eroij(:) &
                                            , flx_s2w_corip1(:, i, j), flx_s2w_corim1(:, i, j) &
                                            , flx_s2w_corjm1(:, i, j), flx_s2w_corjp1(:, i, j) &
                                            )
               IF (l_fluxwat_IWS) THEN
                  CALL lateral_erosion_saveflx_IWS(erolat_res, phieau_ero_ij &
                                                   , phieau_s2w_corip1(i, j) &
                                                   , phieau_s2w_corim1(i, j) &
                                                   , phieau_s2w_corjm1(i, j) &
                                                   , phieau_s2w_corjp1(i, j) &
                                                   )
               END IF
            END IF

            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) + phieau_ero_ij
            END IF
            flx_s2w(:, i, j) = flx_s2w(:, i, j) + flx_s2w_eroij(:)

         ELSE IF (csanmud /= 0.0_rsh) THEN  !erosi/erodab

            ! Output: cumulated time (in hours) elapsed in cohesive regime
            IF (l_outsed_ero_details) var2D_tero_coh(i, j) = var2D_tero_coh(i, j) + (dt1*(erodab/erosi)/3600.0_rsh)   ! tero_coh

            volerod = erodab/csanmud
            DO iv = igrav2 + 1, nv_use ! nv_use=nvp
               flx_s2w_eroij(iv) = flx_s2w_eroij(iv) + volerod*cv_sed(iv, ksmax, i, j)/MF
               cv_sed(iv, ksmax, i, j) = 0.0_rsh
            END DO
            IF (cvolgrv .LE. 0.0_rsh) THEN
               ! reset dzs, poro, and the now-inactive layer's concentrations
               IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                  porowater1 = dzsa*poroa
                  CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 1, &
                                                    phieau_ero_ij=phieau_ero_ij, &
                                                    flx_s2w_eroij=flx_s2w_eroij, &
                                                    porowater1=porowater1, &
                                                    cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j))
               END IF
               dzs(ksmax, i, j) = 0.0_rsh
               poro(ksmax, i, j) = 0.0_rsh
               poro_mud(ksmax, i, j) = 0.0_rsh
               cv_sed(:, ksmax, i, j) = 0.0_rsh
               c_sedtot(ksmax, i, j) = 0.0_rsh
               crel_mud(ksmax, i, j) = 0.0_rsh
               ksmax = ksmax - 1
            ELSE

               mass_sed(:) = 0.0_rsh
               mass_tot = 0.0_rsh
               DO iv = igrav1, igrav2
                  mass_sed(iv) = cv_sed(iv, ksmax, i, j)*dzsa
                  mass_tot = mass_tot + mass_sed(iv)
               END DO

               frac_sed(:) = 0.0_rsh
               DO iv = igrav1, igrav2
                  frac_sed(iv) = mass_sed(iv)/mass_tot
               END DO

               CALL mustang_comp_poro_mixsed(frac_sed, poro_mud(ksmax, i, j), &
                                             crel_mud(ksmax, i, j), poro(ksmax, i, j))

               dzs(ksmax, i, j) = mass_tot/((1.0_rsh - poro(ksmax, i, j))*ros(1))

               IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                  porowater_new = poro(ksmax, i, j)*dzs(ksmax, i, j)
                  porowater1 = dzsa*poroa
                  CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 3, &
                                                    phieau_ero_ij=phieau_ero_ij, &
                                                    flx_s2w_eroij=flx_s2w_eroij, &
                                                    porowater1=porowater1, &
                                                    cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j), &
                                                    porowater_new=porowater_new)
               END IF

               IF (dzs(ksmax, i, j) .GT. dzsmin .OR. ksmax .EQ. ksmi(i, j)) THEN

                  c_sedtot(ksmax, i, j) = 0.0_rsh
                  DO iv = igrav1, igrav2
                     cv_sed(iv, ksmax, i, j) = mass_sed(iv)/dzs(ksmax, i, j)
                     c_sedtot(ksmax, i, j) = c_sedtot(ksmax, i, j) + cv_sed(iv, ksmax, i, j)
                  END DO

               ELSE   ! dzs<=dzsmin

                  CALL mustang_manage_small_mass_in_ksmax(i, j, ksmax, &
                                                          phieau_ero_ij, flx_s2w_eroij, &
                                                          mass_sed)

               END IF
               ! note: when cvolgrv>0 (gravel lag kept, ELSE branch above),
               ! ksmax is deliberately NOT decremented here: next pass
               ! re-tests this same now gravel-armored layer
            END IF  ! end loop on cvolgrv

            IF (l_erolat) THEN
               CALL lateral_erosion_saveflx(erolat_res, flx_s2w_eroij(:) &
                                            , flx_s2w_corip1(:, i, j), flx_s2w_corim1(:, i, j) &
                                            , flx_s2w_corjm1(:, i, j), flx_s2w_corjp1(:, i, j) &
                                            )
               IF (l_fluxwat_IWS) THEN
                  CALL lateral_erosion_saveflx_IWS(erolat_res, phieau_ero_ij &
                                                   , phieau_s2w_corip1(i, j) &
                                                   , phieau_s2w_corim1(i, j) &
                                                   , phieau_s2w_corjm1(i, j) &
                                                   , phieau_s2w_corjp1(i, j) &
                                                   )
               END IF
            END IF

            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) + phieau_ero_ij
            END IF
            flx_s2w(:, i, j) = flx_s2w(:, i, j) + flx_s2w_eroij(:)

            IF (ksmax .GE. ksmi(i, j)) THEN
               dt1 = dt1 - erodab/(MF*ero)
               ! Time is not consumed CONTINUE EROSION
               l_continue_erod = .TRUE.
            END IF

         END IF   ! end test erosi > erodab
      END IF    ! end test erosi=0

      ! fusion of the two superficial layers, as long as dzs (ksmax) <dzsmin

      ! ----------------------------------------------------------
      ! runs every pass, before looping back to retry erosion (not just
      ! once at the end), so a layer that just became too thin gets fused
      ! before the next pass operates on it.

      IF (ero > 0.0_rsh) THEN
         phieau_ero_ij = 0.0_rsh
         flx_s2w_eroij(:) = 0.0_rsh
         fusion = .true.
         DO WHILE (fusion)
            IF (ksmax .GT. ksmi(i, j)) THEN
               IF (dzs(ksmax, i, j) .LE. dzsmin .AND. (dzs(ksmax - 1, i, j) < dzsmax(i, j) .OR. l_consolid)) THEN

                  DO iv = 1, nvp
                     mass_sed(iv) = cv_sed(iv, ksmax, i, j)*dzs(ksmax, i, j)
                  END DO

                  CALL mustang_manage_small_mass_in_ksmax(i, j, ksmax, &
                                                          phieau_ero_ij, flx_s2w_eroij, &
                                                          mass_sed)

               ELSE
                  fusion = .false.
               END IF ! dzs(ksmax,i,j).LE.dzsmin .AND. (dzs(ksmax-1,i,j)< dzsmax(i,j)  .OR. l_consolid)
            ELSE
               fusion = .false.
            END IF ! ksmax.GT.ksmi(i,j)
         END DO ! end of do while (ksmax.GT.ksmi(i,j))

         IF (l_fluxwat_IWS) THEN
            phieau_s2w(i, j) = phieau_s2w(i, j) + phieau_ero_ij
         END IF
         flx_s2w(:, i, j) = flx_s2w(:, i, j) + flx_s2w_eroij(:)

      END IF  ! ero>0

   END SUBROUTINE sed_mustang_erosion_mixture

   !!==============================================================================

   SUBROUTINE sed_mustang_comp_tocr_mixsed(k, i, j, xeros, excespowr, taucr)

      !&E--------------------------------------------------------------------------
      !&E                 ***  SUBROUTINE sed_mustang_comp_tocr_mixsed  ***
      !&E
      !&E ** Purpose : Compute the erosion parameters in sediment layer k :
      !&E   - xeros : erosion constant (kg.m-2.s-1)
      !&E   - excespowr : power of the excess shear stress
      !&E   - taucr : critical shear stress (N.m-2)
      !&E
      !&E ** Description : 0D in a cell, variables OUT : xeros,excespowr,taucr
      !&E          Behavior is controlled by two independent switches:
      !&E            - l_erosion_by_class : selects how the sand/gravel mean
      !&E              diameter/critical stress and the mud concentration
      !&E              (crel_mud if .true., sommud/frvolsangrv if .false.) are
      !&E              computed from cv_sed, and which terms of the ero_option=3
      !&E              formula apply (see below)
      !&E            - ero_option (0/1/2/3) : selects which sand/mud erosion law
      !&E              is used once the mixture's mud fraction is known
      !&E          Variables used from module:
      !&E                         l_erosion_by_class, ero_option
      !&E                         cv_sed, ros_sand_homogen, ros
      !&E                         diam_sed, stresscri0
      !&E                         E0_sand, n_eros_sand, coef_frmudcr1, frmudcr2
      !&E                         l_frmudcr1_uni, frmudcr1_uni
      !&E                         diam_sand_max
      !&E                         E0_sand_option, E0_sand_para, E0_sand_Cst
      !&E                         E0_mud, x1toce_mud, x2toce_mud, n_eros_mud
      !&E                         l_xexp_ero_cst, x1xexp_ero, x2xexp_ero
      !&E                         crel_mud (only read if l_erosion_by_class=.true.)
      !&E
      !&E  !**************************************************************!
      !&E  ! WARNING : the proposed formulas for erosion of               !
      !&E  ! sandy-muddy mixtures are questionable                        !
      !&E  ! and must be tested, improved, changed ...                    !
      !&E  ! Each user can write his law                                  !
      !&E  !**************************************************************!
      !&E
      !&E ** Called by :  sed_mustang_erosion_byclass, sed_mustang_erosion_mixture
      !&E
      !&E ** External calls : mustang_E0sand
      !&E
      !&E--------------------------------------------------------------------------

  !! * Arguments
      INTEGER, INTENT(in) :: k, i, j           ! cell location (i,j) and layer location (k)
      REAL(KIND=rsh), INTENT(out) :: xeros     ! erosion constant (kg.m-2.s-1)
      REAL(KIND=rsh), INTENT(out) :: excespowr ! power of the excess shear stress
      REAL(KIND=rsh), INTENT(out) :: taucr      ! ! critical shear stress (N.m-2)

  !! * Local declarations
      INTEGER            :: iv  ! sediment class
      REAL(KIND=rsh)     :: diamsan ! diameter characteristic of gravel and sand present in the layer (balanced sum of diam of gravels and sands) in m
      REAL(KIND=rsh)     :: taucr_sand ! critical shear stress characteristic of gravel and sand present in the layer(balanced sum of tauc_susp of gravels and sands) in N.m-2
      REAL(KIND=rsh)     :: cmudr ! relative mud concentration in kg.m-3
      REAL(KIND=rsh)     :: frmudsup ! mud fraction
      REAL(KIND=rsh)     :: frmudcr1 ! critical mud fraction under which the behaviour is purely sandy
      REAL(KIND=rsh)     :: sommud, somsan, somgrav
      REAL(KIND=rsh)     :: frvolsan, frvolgrv, frvolsangrv
      REAL(KIND=rsh)     :: pinterp, taucr_mud
      REAL(KIND=rsh)     :: diamsanstar, wssand
      ! use of the van Rijn relation for erosion flux (only valid if sand only)
      REAL(KIND=rsh)     :: rossan, xeromud, coef_tmp, rapexpcoef
      REAL(KIND=rsh)     :: E0_sand_loc

  !!---------------------------------------------------------------------------
  !! * Executable part

      ! compute each type (mud/sand/gravel) quantities and fraction
      sommud = 0.0_rsh
      somsan = 0.0_rsh
      somgrav = 0.0_rsh
      frvolsan = 0.0_rsh
      frvolgrv = 0.0_rsh
      ! calculation of diamsan and taucr_sand from gravels and sands properties
      diamsan = 0.0_rsh
      taucr_sand = 0.0_rsh
      E0_sand_loc = 0.0_rsh
      rossan = ros_sand_homogen !!! WARNING: EVEN IF SEVERAL SANDS, WE ASSUME THAT THEY HAVE THE SAME DENSITY

      ! sommud and somgrav/frvolgrv do not depend on l_erosion_by_class: computed once here
      DO iv = imud1, imud2
         sommud = sommud + cv_sed(iv, k, i, j)
      END DO
      DO iv = igrav1, igrav2
         somgrav = somgrav + cv_sed(iv, k, i, j)
         frvolgrv = frvolgrv + cv_sed(iv, k, i, j)/ros(iv)
      END DO

      DO iv = isand1, isand2
         IF (diam_sed(iv) .LT. diam_sand_max) THEN   ! to remove gravels that are declared as sand
            ! in our configuration before computing mean parameters
            somsan = somsan + cv_sed(iv, k, i, j)
            frvolsan = frvolsan + cv_sed(iv, k, i, j)/ros(iv)
            diamsan = diamsan + diam_sed(iv)*cv_sed(iv, k, i, j)
            taucr_sand = taucr_sand + stresscri0(iv)*cv_sed(iv, k, i, j)
            E0_sand_loc = E0_sand_loc + E0_sand(iv)*cv_sed(iv, k, i, j)
         END IF
      END DO
      DO iv = igrav1, igrav2
         diamsan = diamsan + diam_sed(iv)*cv_sed(iv, k, i, j)
         taucr_sand = taucr_sand + stresscri0(iv)*cv_sed(iv, k, i, j)
         E0_sand_loc = E0_sand_loc + E0_sand(iv)*cv_sed(iv, k, i, j)
      END DO
      frvolsangrv = frvolgrv + frvolsan
      frmudsup = sommud/(somgrav + sommud + somsan + epsilon_mustang)

      IF (isand2 > 0 .AND. (somsan + somgrav) > 0.0_rsh) THEN ! if there is at least one sand or gravel defined and in the layer k
         diamsan = MAX(diamsan/(somsan + somgrav + epsilon_mustang), diam_sed(isand2))
         taucr_sand = MAX(taucr_sand/(somsan + somgrav + epsilon_mustang), stresscri0(isand2))
         IF (l_erosion_by_class) THEN
            E0_sand_loc = MAX(E0_sand_loc/(somsan + somgrav + epsilon_mustang), E0_sand(isand2))
         ELSE ! version V1 : E0_sand_loc recomputed from the averaged diamsan/taucr_sand
            ! via a Van Rijn-style settling-velocity formula, instead of averaging
            ! the per-class E0_sand(iv) table values as done just above
            diamsanstar = diamsan*10000.0_rsh*(g*(rossan/rho0 - 1.0_rsh))**0.33_rsh
            ! according to Soulsby, 1997, and if viscosity = 10-6 m/s :
            wssand = .000001_rsh*((107.33_rsh + 1.049_rsh*diamsanstar**3)**0.5_rsh - 10.36_rsh)/diamsan
            E0_sand_loc = mustang_E0sand(diamsan, taucr_sand, rossan, wssand)
         END IF
      END IF

      IF (l_erosion_by_class) THEN
         cmudr = crel_mud(k, i, j)
      ELSE ! version V1 : cmudr computed locally instead of read from crel_mud
         cmudr = sommud/(1.0_rsh - frvolsangrv)
      END IF

      IF (sommud + somsan .LE. 0.0_rsh) THEN ! sediment could not pass in suspension : only diam > diam_sand_max, gravels
         IF (l_erosion_by_class) THEN ! taucr needed for activelayer calculation
            IF (ero_option == 0) THEN ! keep mud constant values
               xeros = E0_mud
               taucr = taucr_mud
               excespowr = n_eros_mud
            ELSE
               xeros = E0_sand_loc
               taucr = taucr_sand
               excespowr = n_eros_sand
            END IF
         ELSE ! version V1, gravel not in suspension
            xeros = 0.0_rsh
            taucr = 1000.0_rsh
            excespowr = 0.0_rsh
         END IF
      ELSE ! there is mud and/or sand

         frmudcr1 = mustang_comp_frmudcr1(diamsan)
         taucr_mud = x1toce_mud*cmudr**x2toce_mud

         IF (ero_option == 0) THEN ! keep mud constant values

            xeros = E0_mud
            taucr = taucr_mud
            excespowr = n_eros_mud

         ELSE IF (ero_option == 1) THEN

            IF (frmudsup .LE. frmudcr1) THEN ! I) Sandy behavior of the mixture
               xeros = E0_sand_loc
               taucr = taucr_sand
               excespowr = n_eros_sand
            ELSE IF (frmudsup .LE. frmudcr2) THEN ! II) Intermediate sand / mud
               pinterp = (frmudcr2 - frmudsup)/(frmudcr2 - frmudcr1)
        !!! Initial formulation with linear transition in the case of an intermediate mixture
        !!! Le Hir et al (2011)
               xeros = pinterp*E0_sand_loc + (1.0_rsh - pinterp)*E0_mud
               excespowr = pinterp*n_eros_sand + (1.0_rsh - pinterp)*n_eros_mud
               taucr = taucr_sand*pinterp + (1.0_rsh - pinterp)*taucr_mud
            ELSE ! III) Mud Behavior
               xeros = E0_mud
               taucr = taucr_mud
               excespowr = n_eros_mud
            END IF ! frmudsusp

         ELSE IF (ero_option .EQ. 2) THEN

            IF (frmudsup .LE. frmudcr1) THEN ! I) Sandy behavior of the mixture
               xeros = E0_sand_loc
               taucr = taucr_sand
               excespowr = n_eros_sand
            ELSE IF (frmudsup .LE. frmudcr2) THEN ! II) Intermediate sand / mud
               pinterp = (frmudcr2 - frmudsup)/(frmudcr2 - frmudcr1)
        !!! Formulation of Julie Vareilles (2013)
        !!! according to Van Ledden (2001) and Carniello et al (2012)
               xeros = ((E0_sand_loc/E0_mud)**pinterp)*E0_mud
               taucr = ((taucr_sand/taucr_mud)**pinterp)*taucr_mud
               excespowr = ((n_eros_sand/n_eros_mud)**pinterp)*n_eros_mud
            ELSE ! III) Mud Behavior
               xeros = E0_mud
               taucr = taucr_mud
               excespowr = n_eros_mud
            END IF ! frmudsusp

         ELSE IF (ero_option .EQ. 3) THEN

        !!! Formulation of Baptiste Mengual (2017)
        !!! Mengual, B.; Le Hir, P.; Cayocca, F.; Garlan, T.
        !!! Modelling Fine Sediment Dynamics: Towards a Common Erosion Law for Fine Sand, Mud and Mixtures. Water 2017, 9, 564.
        !!! Exponential Formulations of Parameters for a Sand/mud Mixture

            IF (frmudsup .LE. frmudcr1) THEN ! I) Sandy behavior of the mixture
               xeros = E0_sand_loc
               taucr = taucr_sand
               excespowr = n_eros_sand
            ELSE IF (frmudsup .GT. frmudcr2) THEN ! III) Mud Behavior
               xeros = E0_mud
               taucr = taucr_mud
               excespowr = n_eros_mud
            ELSE ! II) Intermediate sand / mud
               IF (.NOT. l_xexp_ero_cst) xexp_ero = x1xexp_ero*frmudcr1 - x2xexp_ero !xexp_ero=f(diamsan) with min/max values based on frmudcr1
               !Mainly based on Fig 2 in Le Hir et al. CSR (2011) but
               !consitent with other experiments from the literature
               !(Mengual et al., 2020)
               ! coef_tmp and the correction of F.Ganthy below are now applied for both
               ! l_erosion_by_class=.true. and .false. (previously V1-only; V2 used
               ! coef_tmp=xexp_ero*(frmudcr1-frmudsup) and a raw EXP(coef_tmp) with no
               ! correction - merged on explicit request, not just a structural change)
               coef_tmp = xexp_ero*(frmudcr2 - frmudsup)/(frmudcr2 - frmudcr1)
               ! correction of  F.Ganthy which allows to avoid the shift when one approaches frmudcr2,
               !   and allows to have a linear relation when xexp_ero tends towards 0 (but must remain different from 0)
               rapexpcoef = (EXP(coef_tmp) - 1.0_rsh)/(EXP(xexp_ero) - 1.0_rsh)
               taucr = (taucr_sand - taucr_mud)*rapexpcoef + taucr_mud
               excespowr = (n_eros_sand - n_eros_mud)*rapexpcoef + n_eros_mud
               xeros = (E0_sand_loc - E0_mud)*rapexpcoef + E0_mud
            END IF ! frmudsusp

         END IF ! ero_option = 0/1/2/3
      END IF ! sommud + somsand

      taucr = MAX(0.00005_rsh, taucr)

      IF (l_outsed_frmudsup) var2D_frmudsup(i, j) = frmudsup
   END SUBROUTINE sed_mustang_comp_tocr_mixsed
   !!==============================================================================

   SUBROUTINE sed_mustang_comp_eros_flx(tenfo, toce, excespowr, xeros, sed_eros_flx)

      !&E--------------------------------------------------------------------------
      !&E                 ***  SUBROUTINE sed_erosion_flux  ***
      !&E
      !&E ** Purpose : computes erosion flux for given stress, critical stress and
      !&E              surficial sediment concentration
      !&E              uses toce, excespowr and xeros computed by sed_tocr
      !&E
      !&E ** Description : Partheniades or adapted Partheniades
      !&E
      !&E ** Called by :  sed_erosion
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
   !! * Arguments
      REAL(KIND=rsh), INTENT(in) :: tenfo, toce
      REAL(KIND=rsh), INTENT(in) :: excespowr, xeros
      REAL(KIND=rsh), INTENT(out) :: sed_eros_flx

   !!---------------------------------------------------------------------------
   !! * Executable part

      ! Partheniades :
      sed_eros_flx = xeros*(tenfo/toce - 1.0_rsh)**excespowr
!   or choice one other formula
!  sed_eros_flx=xeros*corfluero*(tenfo-toce)**excespowr

   END SUBROUTINE sed_mustang_comp_eros_flx

   !!==============================================================================
   SUBROUTINE sed_mustang_effdep(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_effdep ***
      !&E
      !&E ** Purpose : dispatcher - selects the effective-deposition algorithm at
      !&E              runtime according to poro_option.
      !&E--------------------------------------------------------------------------
      INTEGER, INTENT(IN)     :: ifirst, ilast, jfirst, jlast
      INTEGER, INTENT(INOUT)  :: iexchge_MPI_cvwat

      IF (poro_option .EQ. 1) THEN
         CALL sed_mustang_effdep_SEQUENTIAL(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)
      ELSE
         CALL sed_mustang_effdep_BYMIXTURE(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)
      END IF

   END SUBROUTINE sed_mustang_effdep

   !!==============================================================================
   SUBROUTINE sed_mustang_effdep_BYMIXTURE(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_effdep_BYMIXTURE (former "V2") ***
      !&E
      !&E ** Purpose : computes effective deposition
      !&E ** Called by :  mustang_deposition
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
      USE mustang_dredging, ONLY: l_dredging, dump_gravel_flx

   !! * Arguments
      INTEGER, INTENT(IN)  :: ifirst, ilast, jfirst, jlast
      INTEGER, INTENT(INOUT)  :: iexchge_MPI_cvwat

   !! * Local declarations
      REAL(KIND=rsh), DIMENSION(nvp)  :: flx_w2s_loc
      REAL(KIND=rsh), DIMENSION(nvpc) :: frdep, flx_w2s_loca
      INTEGER                        :: i, j, k, iv, ksmin, ksmax, kl, ivp_assoc, isplit
      REAL(KIND=rsh) :: fludep, ddzs, ddzs1, ddzs2, dzsa, dzsisu, dzsi, dzsaici, &
                        dzsgrv, dzssan, dzsmud, dzsnew, dzsa2, dzsa3, ddzs3, ddzs4, ddzs5, ddzs6, &
                        poroa, somalp, somala, cdepiv, porosi, porodep, fluxdissous, &
                        ddzsici, voldepgrv, voldepsan, masdepmud, dzskmanew, porewatera, &
                        sommud, cvolinigrv, cvolinisan, cvolp, cmudr, porewater, porewaterdep, &
                        dvolgrv, dvolsan, dmasmud, dmasmudgrav, dmasmudsand, cordepflu, &
                        cordepfluw, cordepflue, cordepflus, cordepflun, qdep, vitdepo
      LOGICAL        :: l_createnewlayer, l_increase_dep, l_isitcohesive_dep
      REAL(KIND=rsh) :: mass_tot_dep, poro_mud_dep, poro_dep, dzs_dep, &
                        mass_tot, poro_muda, poro_mud_new, &
                        dzsmina, crel_mud_new, crel_mud_dep, &
                        diamgravsan_dep, frmud_dep, frmudcr_dep, mass_tot_depa

      REAL(KIND=rsh), DIMENSION(nvp) :: mass_sed
      REAL(KIND=rsh), DIMENSION(nvpc):: frac_sed_dep, cv_sed_dep, frac_sed, frac_seda, frac_sed_depa
      REAL(KIND=rsh), DIMENSION(nvp):: flx_bedload_in
   !!----------------------------------------------------------------------
   !! * Executable part

      ddzsici = -1000.0_rsh
      iexchge_MPI_cvwat = 0

      DO j = jfirst, jlast
         DO i = ifirst, ilast
            ksmax = ksma(i, j)
            ksmin = ksmi(i, j)
            flx_w2s_loc(:) = 0.0_rsh
            flx_w2s_loca(:) = 0.0_rsh
            frdep(:) = 0.0_rsh
            frac_sed_depa(:) = 0.0_rsh

            flx_bedload_in(:) = 0.0_rsh
            IF (l_bedload) THEN
               ! bedload fluxes
               !   ATTENTION : need to know fls_bx in i+1,J+1,i-1,j-1
               !               have been exchanged with the neighboring processors  in sedim_mustang_update after erosion
               DO iv = ibedload1, ibedload2

                  ! en kg
                  flx_bedload_in(iv) = -MIN(flx_bx(iv, i + 1, j), 0.0_rsh) + MAX(flx_bx(iv, i - 1, j), 0.0_rsh) &
                                       - MIN(flx_by(iv, i, j + 1), 0.0_rsh) + MAX(flx_by(iv, i, j - 1), 0.0_rsh)

                  ! bil_bedload(iv,i,j) a mettre a 0 en debut de run --> cumule tout au long de la simu
                  IF (l_outsed_bedload) THEN
                     var2D_bil_bedload(iv, i, j) = var2D_bil_bedload(iv, i, j) + ((flx_bedload_in(iv) &
                                                                                   - ABS(flx_bx(iv, i, j)) &
                                                                                   - ABS(flx_by(iv, i, j)))/surf_cell(i, j)) ! cumul des bilans en kg/m2
                  END IF

                  ! in kg/m2
                  flx_bedload_in(iv) = flx_bedload_in(iv)/surf_cell(i, j)

                  flx_w2s_sum(iv, i, j) = flx_w2s_sum(iv, i, j) + flx_bedload_in(iv) ! en kg/m2

               END DO
               DO iv = imud2 + 1, nvpc

                  flx_bedload_in(iv) = -MIN(flx_bx(iv, i + 1, j), 0.0_rsh) + MAX(flx_bx(iv, i - 1, j), 0.0_rsh) &
                                       - MIN(flx_by(iv, i, j + 1), 0.0_rsh) + MAX(flx_by(iv, i, j - 1), 0.0_rsh)

                  ! in kg/m2
                  flx_bedload_in(iv) = flx_bedload_in(iv)/surf_cell(i, j)

                  flx_w2s_sum(iv, i, j) = flx_w2s_sum(iv, i, j) + flx_bedload_in(iv)

               END DO

               !bil_bedload_int
               IF (l_outsed_bedload) THEN
                  var2D_bil_bedload_int(i, j) = SUM(var2D_bil_bedload(ibedload1:ibedload2, i, j))
               END IF

            END IF

            ! updating effective deposition :  (flx_w2s) is implicit in the vertical advection scheme
            !      flux exprime en Masse/m2 integre sur le  pas de temps vrai (demi pas de temps dans MARS)
            ! loop including gravels as there may now be gravel coming from adjacent meshes
            ! In addition the algorithm was written to take into account a deposit of gravel

            DO iv = 1, nv_use   ! nv_use=nvp
               IF (l_slipdeposit) THEN
                  flx_w2s_loc(iv) = MAX(0.0_rsh, flx_w2s_sum(iv, i, j) + flx_w2s_corin(iv, i, j) &
                                        + flx_w2s_corip1(iv, i - 1, j) + flx_w2s_corim1(iv, i + 1, j) &
                                        + flx_w2s_corjp1(iv, i, j - 1) + flx_w2s_corjm1(iv, i, j + 1))
               ELSE
                  flx_w2s_loc(iv) = MAX(0.0_rsh, flx_w2s_sum(iv, i, j))
               END IF

               flx_w2s_sum(iv, i, j) = 0.0_rsh

               ! MF /= 1 only if l_morphocoupl
               flx_w2s_loc(iv) = MF*flx_w2s_loc(iv)

            END DO

            IF (l_dredging) THEN
               DO iv = igrav1, igrav2
                  flx_w2s_loc(iv) = flx_w2s_loc(iv) + dump_gravel_flx(iv, i, j)
                  ! reset to zero after deposit
                  dump_gravel_flx(iv, i, j) = 0.
               END DO
            END IF

            fludep = 0.0_rsh
            DO iv = 1, nvpc
               fludep = fludep + flx_w2s_loc(iv)

               !flx_w2s_save
               IF (l_outsed_flx_s2w_w2s) THEN
                  var2D_flx_w2s(iv, i, j) = var2D_flx_w2s(iv, i, j) &
                                            + flx_w2s_loc(iv) - flx_bedload_in(iv)
               END IF
            END DO

            IF (l_outsed_flx_s2w_w2s) THEN
            DO iv = isand1, isand2
               var2D_flx_w2s_noncoh(i, j) = var2D_flx_w2s_noncoh(i, j) &
                                            + flx_w2s_loc(iv) - flx_bedload_in(iv)  ! flx_w2s_noncoh
            END DO
            END IF
            IF (l_outsed_flx_s2w_w2s) THEN
            DO iv = imud1, imud2
               var2D_flx_w2s_coh(i, j) = var2D_flx_w2s_coh(i, j) + flx_w2s_loc(iv) ! flx_w2s_coh
            END DO
            END IF
            voldepgrv = 0.0_rsh
            voldepsan = 0.0_rsh
            masdepmud = 0.0_rsh

            !test 1 (deposit)
            IF (fludep .GT. epsi30_MUSTANG) THEN
               l_increase_dep = .FALSE.

               ! case 1:  there is deposition
               ! ****************************

               ! characterising deposition:
               DO iv = igrav1, igrav2
                  voldepgrv = voldepgrv + flx_w2s_loc(iv)/ros(iv) ! in m
               END DO
               DO iv = igrav1, igrav2
                  frdep(iv) = flx_w2s_loc(iv)/(voldepgrv + epsi30_mustang) ! in kg/m3
               END DO
               DO iv = isand1, isand2
                  voldepsan = voldepsan + flx_w2s_loc(iv)/ros(iv) ! in m
               END DO
               DO iv = isand1, isand2
                  frdep(iv) = flx_w2s_loc(iv)/(voldepsan + epsi30_mustang) ! in kg/m3
               END DO
               DO iv = imud1, imud2
                  masdepmud = masdepmud + flx_w2s_loc(iv) ! in kg/m2
               END DO
               DO iv = imud1, imud2
                  frdep(iv) = flx_w2s_loc(iv)/(masdepmud + epsi30_mustang) ! SU
               END DO

               mass_tot_dep = 0.0_rsh
               DO iv = igrav1, imud2
                  mass_tot_dep = mass_tot_dep + flx_w2s_loc(iv)
               END DO

               DO iv = igrav1, imud2
                  frac_sed_dep(iv) = flx_w2s_loc(iv)/mass_tot_dep
               END DO

               poro_mud_dep = 1.0_rsh - (cfreshmud/ros(1))

               crel_mud_dep = cfreshmud

               CALL mustang_comp_poro_mixsed(frac_sed_dep, poro_mud_dep, &
                                             crel_mud_dep, poro_dep)

               dzs_dep = mass_tot_dep/((1.0_rsh - poro_dep)*ros(1))

               l_createnewlayer = .TRUE. ! According to different tests, the booleen will be re-refreshed

               IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                  ! to keep in mind the amount of water coming from the water column by the deposit (used in case of l_increase_dep=T)
                  porewaterdep = poro_dep*dzs_dep
               END IF

               !test  (sediment exist)
               IF (ksmax .GE. ksmi(i, j)) THEN

                  ! case 1.1: sediment already exists
                  ! ---------------------------------
                  ! characterising previous surficial sediment:

                  sommud = 0.0_rsh
                  DO iv = imud1, imud2
                     sommud = sommud + cv_sed(iv, ksmax, i, j)
                  END DO
                  cvolinigrv = 0.0_rsh
                  DO iv = igrav1, igrav2
                     cvolinigrv = cvolinigrv + cv_sed(iv, ksmax, i, j)/ros(iv)
                  END DO
                  cvolinisan = 0.0_rsh
                  DO iv = isand1, isand2
                     cvolinisan = cvolinisan + cv_sed(iv, ksmax, i, j)/ros(iv)
                  END DO
                  cmudr = crel_mud(ksmax, i, j)

                  poro_muda = poro_mud(ksmax, i, j)
                  poroa = poro(ksmax, i, j)
                  dzsa = dzs(ksmax, i, j)

                  frac_seda(:) = 0.0_rsh
                  if (c_sedtot(ksmax, i, j) > 0._rsh) then
                  DO iv = 1, nvpc
                     frac_seda(iv) = cv_sed(iv, ksmax, i, j)/c_sedtot(ksmax, i, j)
                  END DO
                  dzsmina = dzsmin
                  end if

                  !test  (mixing layer)
                  IF (cmudr .LE. cmudcr) THEN
                     ! The surface sediment in ksmax is not consolidated,
                     ! the mixture is therefore the solution envisaged, while taking care to respect the dzsmax criterion.
                     ! Note: a layer thickness may exceed dzsmax if dzs (ksmax, i, j) <dzsmax (i, j) at the beginning of
                     !       the time step and it is decided to mix with a significant deposit.
                     !       It is only at the next time step that we take into account that we have exceeded dzsmax.
                     IF ((dzsa .LT. MAX(dzsmax(i, j), 2.0_rsh*dzsmina))) THEN
                        ! If we want to mix and we can do it while respecting the dzsmax criterion
                        ! Important note: we take the MAX (dzsmax (i, j), 2.0_rsh * dzsmina) for cases where we would prescribe
                        ! a dzsmax smaller than the diameter of the coarsest class ...
                        ! (typically 5 mm in the Seine configuration then we have a gravel of 10 mm)
                        !  In this case -> it will be a problem if we increase a deposition with dzsmina (l_increase_dep = True)
                        !   ... because there will be a risk of negative thickness of the existing layer
                        l_createnewlayer = .FALSE.
                        l_increase_dep = .FALSE.
                     ELSE
                        ! If we want to mix but we do not because the existing layer has already reached the max
                        ! between dzsmax and 2 * dzsmina
                        ! So we create a layer by asking the question of the physical meaning of the quantities
                        ! that we are preparing to deposit
                        l_createnewlayer = .TRUE.
                        IF (dzs_dep .LT. dzsmin) THEN
                           ! In this case the quantities to be deposited are very small and considered not sufficient to justify
                           ! the creation of a new layer.
                           ! So we decide to take some of the existing ksmax layer to increase this deposit
                           l_increase_dep = .TRUE.
                        ELSE
                           ! In this case, the quantities to be deposited are sufficient,
                           ! a new layer is created with the amounts to be deposited.
                           l_increase_dep = .FALSE.
                        END IF
                     END IF
                  ELSE
                     ! The sediment in ksmax is consolidated and we want to preserve the layer
                     ! We decide to create a new layer by asking the question
                     ! 1- the physical meaning of the quantities that we have to deposit
                     ! 2- the nature of the deposit, cohesive or not
                     ! 3- the thickness of the existing ksmax layer
                     IF (dzs_dep .LT. dzsmin) THEN
                        ! In this case, the quantities to be deposited are very small and are not
                        ! sufficient to justify the creation of a new layer

                        ! Test whether the sediment to be deposited is of the non-cohesive or cohesive type
                        diamgravsan_dep = 0.0_rsh
                        DO iv = igrav1, isand2
                           diamgravsan_dep = diamgravsan_dep + diam_sed(iv)*(frac_sed_dep(iv) &
                                                                             /(SUM(frac_sed_dep(igrav1:isand2)) + epsilon_mustang))
                        END DO
                        IF (isand2 > 0) THEN
                           diamgravsan_dep = MAX(diamgravsan_dep, diam_sed(isand2))
                        END IF

                        frmud_dep = SUM(frac_sed_dep(imud1:imud2))
                        frmudcr_dep = mustang_comp_frmudcr1(diamgravsan_dep)

                        IF (frmud_dep .GE. frmudcr_dep) THEN
                           l_isitcohesive_dep = .TRUE.
                        ELSE
                           l_isitcohesive_dep = .FALSE.
                        END IF

                        IF ((.NOT. l_isitcohesive_dep) .AND. (dzsa .LT. dzsmax(i, j))) THEN
                           ! The sediments to be deposited are essentially non-cohesive
                           ! In this case, in order to avoid overly artificially increasing our
                           ! erodable vase stock in ksmax, we decided to mix these non-cohesive deposits
                           ! with the existing layer until reaching dzsmax
                           l_createnewlayer = .FALSE.
                           l_increase_dep = .FALSE.
                        ELSE
                           IF (dzsa .GT. 2.0_rsh*dzsmina) THEN
                              ! So we decide to take some of the existing ksmax layer to increase
                              ! this deposit because it is thick enough to be reduced by half
                              l_createnewlayer = .TRUE.
                              l_increase_dep = .TRUE.
                           ELSE
                              ! The ksmax layer is too thin to increase the deposit
                              ! -> we mix
                              l_createnewlayer = .FALSE.
                              l_increase_dep = .FALSE.
                           END IF
                        END IF
                     ELSE
                        ! In this case, the quantities to be deposited are sufficient and a new layer is created.
                        l_createnewlayer = .TRUE.
                        l_increase_dep = .FALSE.
                     END IF
                  END IF
               !!!
                  !IF (l_createnewlayer==.FALSE. .AND. l_increase_dep==.TRUE.) &
                  !   print *,' !!! l_createnewlayer==.FALSE. .AND. l_increase_dep==.TRUE. !!! --> contradictory'

                  IF (.NOT. l_createnewlayer) THEN

                 !!!!!!!!!!!!!!!!!!!!!!!
                 !!!!!! MIXING !!!!!!!!!
                 !!!!!!!!!!!!!!!!!!!!!!!

                     ! mixing deposits with upper layer with no restriction
                     ! if surficial sediment is not consolidated and if the upper
                     ! layer thickness at the beginning of the true dt (1/2 dt in MARS) does not exceed dzsmax.
                     ! Simplification: Henceforth, dzsmax /dzsmin criteria do not intervene within a time step

                     IF (masdepmud + sommud*dzsa .GT. 0.0_rsh) THEN
                        poro_mud_new = (masdepmud/(masdepmud + sommud*dzsa))*poro_mud_dep + &
                                       ((sommud*dzsa)/(masdepmud + sommud*dzsa))*poro_muda
                        crel_mud_new = (masdepmud/(masdepmud + sommud*dzsa))*crel_mud_dep + &
                                       ((sommud*dzsa)/(masdepmud + sommud*dzsa))*crel_mud(ksmax, i, j)
                     ELSE
                        poro_mud_new = 0.0_rsh
                        crel_mud_new = 0.0_rsh
                     END IF

                     mass_tot = 0.0_rsh
                     DO iv = igrav1, imud2
                        mass_sed(iv) = cv_sed(iv, ksmax, i, j)*dzsa + flx_w2s_loc(iv)
                        mass_tot = mass_tot + mass_sed(iv)
                     END DO

                     DO iv = igrav1, imud2
                        frac_sed(iv) = mass_sed(iv)/mass_tot
                     END DO

                     CALL mustang_comp_poro_mixsed(frac_sed, poro_mud_new, &
                                                   crel_mud_new, poro(ksmax, i, j))

                     dzs(ksmax, i, j) = mass_tot/((1.0_rsh - poro(ksmax, i, j))*ros(1))
                     dzsi = 1.0_rsh/dzs(ksmax, i, j)

                     DO iv = igrav1, imud2
                        cv_sed(iv, ksmax, i, j) = mass_sed(iv)*dzsi
                     END DO

                     IF (dzs(ksmax, i, j) .LT. 0.0_rsh) THEN
                        print *, '  something goes wrong in case of l_createnewlayer==.FALSE.'
                        print *, '   dzsa=', dzsa, '  new dzs(ksmax,i,j)=', dzs(ksmax, i, j), ' new poro=', poro(k, i, j)
                        print *, '   flx_w2s_loc(:)=', flx_w2s_loc(:)
                        print *, '   poro_dep=', poro_dep, ' dzs_dep=', dzs_dep
                        print *, '   crel_mud(ksmax,i,j)=', crel_mud(ksmax, i, j), ' poro(ksmax,i,j)=', poro(ksmax, i, j)
                     END IF

                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc == 0) THEN
                           ! its own settling velocity , totaly integrated in this layer
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + flx_w2s_loc(iv))*dzsi

                        ELSE IF (ivp_assoc < imud1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      mass_tot_dep*frac_sed_dep(ivp_assoc))*dzsi

                        ELSE
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa &
                                                      + flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      masdepmud*frdep(ivp_assoc))*dzsi

                        END IF

                     END DO
                     k = ksmax
                     c_sedtot(k, i, j) = 0.0_rsh
                     DO iv = 1, nvpc
                        c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                     END DO

                     crel_mud(k, i, j) = crel_mud_new
                     poro_mud(k, i, j) = poro_mud_new ! Actualisation de la porosite de la vase liee au melange

                     !print *,''
                     !print *,' CHARACTERISTICS OF THE MIXED SEDIMENT LAYER'
                     !print *,'ksmax=',ksmax,' check: must be equal to ',k
                     !print *,'poro(ksmax,i,j)=',poro(ksmax,i,j),' (suite au CALL mustang_comp_poro_mixsed)'
                     !print *,'poro_mud(ksmax,i,j)=poro_mud_new=',poro_mud(ksmax,i,j)
                     !print *,'dzs(ksmax,i,j)=',dzs(k,i,j)
                     !print *,'cv_sed(:,ksmax,i,j)=',cv_sed(:,k,i,j)
                     !print *,''

                     IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                        ! dissolved variable in pore waters and water fluxes at the interface
                        !--------------------------------------------------------------------
                        !  ==> flx_s2w and cv_sed and phieau_s2w
                        ! deposit mixing in surface layer ==> code 5
                        porewatera = poroa*dzsa
                        porewater = poro(ksmax, i, j)*dzs(ksmax, i, j)
                        CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 5, &
                                                          porowater1=porewatera, &
                                                          cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j), &
                                                          porowater_new=porewater)
                     END IF

                  END IF ! test on l_createnewlayer=F (mixing)

                  IF (l_increase_dep) THEN

                !!!!!!!!!!!!!!!!!!!!!!!
                !!!!!! NEW LAYER !!!!!!
                !!!!!!!!!!!!!!!!!!!!!!!

                 !!! Modif of deposits charac
                     IF (masdepmud + sommud*dzsmina .GT. 0.0_rsh) THEN
                        poro_mud_dep = (masdepmud/(masdepmud + sommud*dzsmina))*(1.0_rsh - (cfreshmud/ros(1))) + &
                                       ((sommud*dzsmina)/(masdepmud + sommud*dzsmina))*poro_muda
                        crel_mud_dep = (masdepmud/(masdepmud + sommud*dzsmina))*cfreshmud + &
                                       ((sommud*dzsmina)/(masdepmud + sommud*dzsmina))*crel_mud(ksmax, i, j)
                     ELSE
                        poro_mud_dep = 0.0_rsh
                        crel_mud_dep = 0.0_rsh
                     END IF

                     IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                        ! to keep in mind the amount of water coming from the ksmax layer to go into the new layer
                        porewatera = poroa*dzsmina
                     END IF
                     ! keep in memory flx_w2s_loc before increase_dep for evaluating associated non constitutive variables
                     flx_w2s_loca(igrav1:imud2) = flx_w2s_loc(igrav1:imud2)
                     mass_tot_depa = mass_tot_dep
                     frac_sed_depa(:) = frac_sed_dep(:)
                     mass_tot_dep = 0.0_rsh
                     DO iv = igrav1, imud2
                        flx_w2s_loc(iv) = flx_w2s_loc(iv) + cv_sed(iv, ksmax, i, j)*dzsmina
                        mass_tot_dep = mass_tot_dep + flx_w2s_loc(iv)
                     END DO

                     DO iv = igrav1, imud2
                        frac_sed_dep(iv) = flx_w2s_loc(iv)/mass_tot_dep
                     END DO

                     CALL mustang_comp_poro_mixsed(frac_sed_dep, poro_mud_dep, &
                                                   crel_mud_dep, poro_dep)

                     dzs_dep = mass_tot_dep/((1.0_rsh - poro_dep)*ros(1))

                 !!! Modif of ksmax layer
                     dzs(ksmax, i, j) = dzsa - dzsmina

                     IF (dzs(ksmax, i, j) .LT. dzsmina) THEN
                        print *, ' in case of l_increase_dep=', l_increase_dep
                        print *, '  something goes wrong :'
                        print *, '  dzsa=', dzsa, ' dzsmina=', dzsmina, ' new dzs(ksmax,i,j)=', dzs(ksmax, i, j)
                     END IF

                  END IF ! test on l_increase_dep
               END IF !  (sedment exist) test on ksmax < or > than ksmi(i,j)

               ! ** if l_createnewlayer==.False. **
               !            no existing sediment or no mixing with underlying layer
               !            because of constrasting features (existing sediment already consolidated)
               !            --> both conditions lead to the creation of a new layer
               ! -----------------------------------------------------------

               ! test  (new layer)
               IF (l_createnewlayer) THEN

                  ! actual constitution of the new layer:
                  ! -------------------------------------

                  IF (ksmax .EQ. ksdmax) THEN
                     CALL mustang_merge_bottomlayers(i, j, ksmax)

                  END IF

                  ksmax = ksmax + 1
                  dzs(ksmax, i, j) = dzs_dep
                  dzsi = 1.0_rsh/dzs(ksmax, i, j)

                  DO iv = igrav1, imud2
                     !cv_sed(iv,ksmax,i,j)=cv_sed_dep(iv)
                     cv_sed(iv, ksmax, i, j) = flx_w2s_loc(iv)*dzsi
                  END DO

                  IF (l_increase_dep) THEN
                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc == 0) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax - 1, i, j)*dzsmina + flx_w2s_loc(iv))*dzsi
                        ELSE IF (ivp_assoc < imud1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax - 1, i, j)*dzsmina + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loca(ivp_assoc) + epsi30_mustang)* &
                                                      mass_tot_depa*frac_sed_depa(ivp_assoc))*dzsi

                        ELSE
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax - 1, i, j)*dzsmina &
                                                      + flx_w2s_loc(iv)/(flx_w2s_loca(ivp_assoc) + epsi30_mustang)* &
                                                      masdepmud*frdep(ivp_assoc))*dzsi

                        END IF
                     END DO
                  ELSE
                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc .NE. 0) THEN
                           cv_sed(iv, ksmax, i, j) = flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                     cv_sed(ivp_assoc, ksmax, i, j)
                        ELSE
                           cv_sed(iv, ksmax, i, j) = flx_w2s_loc(iv)*dzsi
                        END IF
                     END DO
                  END IF

                  ! computing total concentration and porosity of the surf.layer:
                  ! -------------------------------------------------------------
                  k = ksmax
                  c_sedtot(k, i, j) = 0.0_rsh
                  DO iv = 1, nvpc
                     c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                  END DO
                  crel_mud(k, i, j) = crel_mud_dep
                  poro(k, i, j) = poro_dep
                  poro_mud(k, i, j) = poro_mud_dep

                  IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
                     ! dissolved variable in pore waters and water fluxes at the interface
                     !--------------------------------------------------------------------
                     !  ==> flx_s2w and cv_sed and phieau_s2w
                     porewater = poro(ksmax, i, j)*dzs(ksmax, i, j)
                     IF (l_increase_dep) THEN
                        ! create a new surface layer with deposit and the old ksmax layer==>  7  (input of pore water from water column)
                        CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 7, &
                                                          porowater1=porewatera, &
                                                          cv_sed1=cv_sed(-1:nv_adv, ksmax - 1, i, j), &
                                                          porowater2=porewaterdep, &
                                                          porowater_new=porewater)

                     ELSE
                        ! create a new surface layer with deposit ==> code 6 (input of pore water from water column)
                        CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 6, &
                                                          porowater_new=porewater)
                     END IF
                  END IF

                  ! to avoid increasing the thickness of the surface layer
                  IF (ksmax .LT. ksdmax .AND. ksmax > ksmi(i, j)) THEN
                     IF (dzs(ksmax, i, j) > dzsmax(i, j) + 5.0_rsh*dzsmin) THEN
                        dzs(ksmax + 1, i, j) = MIN(dzs(ksmax, i, j) - dzsmax(i, j), dzsmax(i, j))
                        dzs(ksmax, i, j) = dzs(ksmax, i, j) - dzs(ksmax + 1, i, j)
                        poro(ksmax + 1, i, j) = poro(ksmax, i, j)
                        poro_mud(ksmax + 1, i, j) = poro_mud(ksmax, i, j)
                        crel_mud(ksmax + 1, i, j) = crel_mud(ksmax, i, j)
                        cv_sed(:, ksmax + 1, i, j) = cv_sed(:, ksmax, i, j)
                        c_sedtot(ksmax + 1, i, j) = c_sedtot(ksmax, i, j)
                        ksmax = ksmax + 1
                     END IF
                  END IF

               END IF  !  test  (new layer)

            ELSE   ! test  (fludep < 0 no deposition)

               ! no deposition
               ! ****************

               ! computing flx_w2s for dissolved var., to be used in the next time step:
               ! -----------------------------------------------------------------------
               IF (l_diss_insed) THEN
               DO iv = nvp + 1, nv_adv
                  flx_w2s(iv, i, j) = 0.0_rsh
               END DO
               flx_w2s(-1, i, j) = 0.0_rsh
               flx_w2s(0, i, j) = 0.0_rsh
               END IF

               ! accounting for possible deposition of non constitutive particulate variable:
               ! ----------------------------------------------------------------------------
               IF (ksmax .GE. ksmi(i, j)) THEN
                  DO iv = nvpc + 1, nvp
                     cv_sed(iv, ksmax, i, j) = cv_sed(iv, ksmax, i, j) + flx_w2s_loc(iv)/dzs(ksmax, i, j)
                  END DO
               ELSE
                  ! no sediment
                  DO iv = nvpc + 1, nvp
#ifdef key_MARS
#if defined key_siggen || defined key_gencoord
                     cw_bottom_mustang(iv, i, j) = cw_bottom_mustang(iv, i, j) &
                                                   + flx_w2s_loc(iv)/(epn_bottom_mustang(i, j))
#else
                     cw_bottom_mustang(iv, i, j) = cw_bottom_mustang(iv, i, j) &
                                                   + flx_w2s_loc(iv)/(epn_bottom_mustang(i, j))
#endif
#else
                     ! To Program  **TODO**
#endif
                     iexchge_MPI_cvwat = 1
                  END DO
               END IF

            END IF  ! test  (fludep < 0 no deposition)

            ! updating ksma ( ksmax can be modified in the routine)
            ksma(i, j) = ksmax
            dzs(ksma(i, j) + 1:ksdmax, i, j) = 0.0_rsh
            poro(ksma(i, j) + 1:ksdmax, i, j) = 0.0_rsh

            IF (l_outsed_dzs_ksmax) var2D_dzs_ksmax(i, j) = dzs(ksmax, i, j)  ! dzs at sediment surface

         END DO  ! loop on i
      END DO    ! loop on j

   END SUBROUTINE sed_mustang_effdep_BYMIXTURE
   !!==============================================================================

   SUBROUTINE sed_mustang_effdep_SEQUENTIAL(ifirst, ilast, jfirst, jlast, iexchge_MPI_cvwat)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_effdep_SEQUENTIAL (former "V1") ***
      !&E
      !&E ** Purpose : computes effective deposition
      !&E ** Called by :  mustang_deposition
      !&E
      !&E--------------------------------------------------------------------------
   !! * Modules used
      USE mustang_dredging, ONLY: l_dredging, dump_gravel_flx

   !! * Arguments
      INTEGER, INTENT(IN)  :: ifirst, ilast, jfirst, jlast
      INTEGER, INTENT(INOUT)  :: iexchge_MPI_cvwat

   !! * Local declarations
      REAL(KIND=rsh), DIMENSION(nvp)  :: flx_w2s_loc
      REAL(KIND=rsh), DIMENSION(nvpc) :: frdep
      INTEGER                        :: i, j, k, iv, ksmin, ksmax, kl, ivp_assoc, isplit
      REAL(KIND=rsh) :: fludep, ddzs, ddzs1, ddzs2, dzsa, dzsisu, dzsi, dzsaici, &
                        dzsgrv, dzssan, dzsmud, dzsnew, dzsa2, dzsa3, ddzs3, ddzs4, ddzs5, ddzs6, &
                        poroa, somalp, somala, cdepiv, porosi, dzpoi, porodep, fluxdissous, &
                        ddzsici, voldepgrv, voldepsan, masdepmud, dzskmanew, porewatera, &
                        sommud, cvolinigrv, cvolinisan, cvolp, cmudr, porewater, &
                        dvolgrv, dvolsan, dmasmud, dmasmudgrav, dmasmudsand, cordepflu, &
                        cordepfluw, cordepflue, cordepflus, cordepflun, &
                        dmasmud1, dmasmud2, dmasmud3, dmasmud4

   !!----------------------------------------------------------------------
   !! * Executable part

      ddzsici = -1000.0_rsh
      flx_w2s_loc(:) = 0.0_rsh
      frdep(:) = 0.0_rsh
      iexchge_MPI_cvwat = 0

      DO j = jfirst, jlast
         DO i = ifirst, ilast

            ksmax = ksma(i, j)
            ksmin = ksmi(i, j)

            ! updating effective deposition :  (flx_w2s) is implicit in the vertical advection scheme
            ! hence multiplied here by the newly computed concentration at each sub time step and cumulated
            DO iv = igrav2 + 1, nv_use   ! nv_use=nvp
               IF (l_slipdeposit) THEN
                  flx_w2s_loc(iv) = MAX(0.0_rsh, flx_w2s_sum(iv, i, j) + flx_w2s_corin(iv, i, j) &
                                        + flx_w2s_corip1(iv, i - 1, j) + flx_w2s_corim1(iv, i + 1, j) &
                                        + flx_w2s_corjp1(iv, i, j - 1) + flx_w2s_corjm1(iv, i, j + 1))
               ELSE
                  flx_w2s_loc(iv) = MAX(0.0_rsh, flx_w2s_sum(iv, i, j))
               END IF

               flx_w2s_sum(iv, i, j) = 0.0_rsh

               ! MF /= 1 only if l_morphocoupl
               flx_w2s_loc(iv) = MF*flx_w2s_loc(iv)

               !flx_w2s_save
               IF (l_outsed_flx_s2w_w2s) var2D_flx_w2s(iv, i, j) = var2D_flx_w2s(iv, i, j) + flx_w2s_loc(iv)

            END DO

            IF (l_dredging) THEN
               DO iv = igrav1, igrav2
                  flx_w2s_loc(iv) = flx_w2s_loc(iv) + dump_gravel_flx(iv, i, j)
                  ! reset to zero after deposit
                  dump_gravel_flx(iv, i, j) = 0.
               END DO
            END IF

            fludep = 0.0_rsh
            DO iv = 1, nvpc
               fludep = fludep + flx_w2s_loc(iv)
            END DO

            voldepgrv = 0.0_rsh
            voldepsan = 0.0_rsh
            masdepmud = 0.0_rsh
            dmasmud1 = 0.0_rsh
            dmasmud2 = 0.0_rsh
            dmasmud3 = 0.0_rsh
            dmasmud4 = 0.0_rsh

            IF (fludep .GT. epsi30_MUSTANG) THEN

               ! case 1:  there is deposition
               ! ****************************

               ! characterising deposition:
               DO iv = igrav1, igrav2
                  voldepgrv = voldepgrv + flx_w2s_loc(iv)/ros(iv)
               END DO
               DO iv = igrav1, igrav2
                  frdep(iv) = flx_w2s_loc(iv)/(voldepgrv + epsi30_mustang)
               END DO
               DO iv = isand1, isand2
                  voldepsan = voldepsan + flx_w2s_loc(iv)/ros(iv)
               END DO
               DO iv = isand1, isand2
                  frdep(iv) = flx_w2s_loc(iv)/(voldepsan + epsi30_mustang)
               END DO
               DO iv = imud1, imud2
                  masdepmud = masdepmud + flx_w2s_loc(iv)
               END DO
               DO iv = imud1, imud2
                  frdep(iv) = flx_w2s_loc(iv)/(masdepmud + epsi30_mustang)
               END DO

               IF (ksmax .GE. ksmi(i, j)) THEN

                  ! case 1.1: sediment already exists
                  ! ---------------------------------
                  ! characterising previous surficial sediment:

                  sommud = 0.0_rsh
                  DO iv = imud1, imud2
                     sommud = sommud + cv_sed(iv, ksmax, i, j)
                  END DO
                  cvolinigrv = 0.0_rsh
                  DO iv = igrav1, igrav2
                     cvolinigrv = cvolinigrv + cv_sed(iv, ksmax, i, j)/ros(iv)
                  END DO
                  cvolinisan = 0.0_rsh
                  DO iv = isand1, isand2
                     cvolinisan = cvolinisan + cv_sed(iv, ksmax, i, j)/ros(iv)
                  END DO
                  cmudr = sommud/(1.0_rsh - cvolinisan - cvolinigrv)

                  IF (cmudr .LE. cmudcr) THEN

                     ! case 1.1.1: surficial sediment is not consolidated
                     ! --------------------------------------------------
                     ! mixing deposits with upper layer, until completion:

                     dzsa = dzs(ksmax, i, j)

                     ! first, gravels deposition :
                     ! ---------------------------
                     ! dvolgrv represents the volume of gravel that is inserted into
                     ! the existing sediment, by densifying it
                     ! it will remain to be deposited at the volume concentration
                     ! cvolmaxsort, whose ddzs2 in the existing layer, ddzs1 in
                     ! a new layer
                     dvolgrv = MIN(voldepgrv, dzsa*(cvolmaxsort - cvolinigrv), dzsa*(cvolmaxmel - cvolinigrv - cvolinisan))
                     dvolgrv = MAX(dvolgrv, 0.0_rsh)
                     ddzs = (voldepgrv - dvolgrv)/cvolmaxsort
                     ddzsici = ddzs
                     dzsaici = dzsa
                     IF ((dzsa + ddzs) .LE. dzsmax(i, j)) THEN
                        ddzs1 = 0.0_rsh
                     ELSEIF (dzsa .GE. dzsmax(i, j)) THEN
                        ddzs1 = ddzs
                     ELSE
                        ddzs1 = dzsa + ddzs - dzsmax(i, j)
                     END IF
                     !ddzs1=max(0.0_rsh,dzsa+ddzs-dzsmax(i,j))t
                     ddzs2 = ddzs - ddzs1
                     dzsa2 = dzsa + ddzs2
                     voldepgrv = ddzs1*cvolmaxsort

                     ! sand deposition :
                     ! -----------------
                     ! modification du calcul de dvolsan (9 janvier 2012)
                     !dvolsan=MIN(voldepsan,dzsa2*cvolmaxsort-dzsa*cvolinisan, &
                     !                      dzsa2*cvolmaxmel-dzsa*(cvolinigrv+cvolinisan)-ddzs2*cvolmaxsort)
                     ! ajout dvolgrv
                     dvolsan = MIN(voldepsan, dzsa2*(poro(ksmax, i, j) - poro_min) - dvolgrv, &
                                   dzsa2*cvolmaxsort - dzsa*cvolinisan, &
                                   dzsa2*cvolmaxmel - dzsa*(cvolinigrv + cvolinisan) - ddzs2*cvolmaxsort)
                     dvolsan = MAX(dvolsan, 0.0_rsh)
                     ! une partie des sables dvolsab (avec repartition frdep)
                     ! vient densifier l epaisseur dzsa2,l autre partie vient creer
                     ! une surepaisseur ddzs4 (repartition frdep) et
                     ! contribuer a une nouvelle couche pour ddzs3 (repartition frdep)
                     ! some of the sands dvolsab (with distribution frdep)
                     ! just densify the thickness dzsa2, the other part just create
                     ! a large amount of ddzs4 (distribution frdep) and
                     ! contribute to a new layer for ddzs3 (distribution frdep)
                     ddzs = (voldepsan - dvolsan)/cvolmaxsort
                     ! suppression de la ligne suivante (9 janvier 2012)
                     !voldepsan=0.0_rsh
                     IF ((dzsa2 + ddzs) .LE. dzsmax(i, j)) THEN
                        ddzs3 = 0.0_rsh
                     ELSEIF (dzsa2 .GE. dzsmax(i, j)) THEN
                        ddzs3 = ddzs
                     ELSE
                        ddzs3 = dzsa2 + ddzs - dzsmax(i, j)
                     END IF
                     !ddzs3=max(0.0_rsh,dzsa2+ddzs-dzsmax(i,j))
                     ddzs4 = ddzs - ddzs3
                     dzsa3 = dzsa2 + ddzs4
                     voldepsan = ddzs3*cvolmaxsort

                     ! mud deposition :
                     ! ----------------
                     ! une partie des vases dmasmud (avec repartition frdep)
                     ! vient densifier l epaisseur dzsa3, l autre partie vient creer
                     ! une surepaisseur ddzs6 (repartition frdep) et
                     ! contribuer a une nouvelle couche pour ddzs5 (repartition frdep)
                     ! some of the dmasmud muds (with frdep distribution)
                     ! just densify the thickness dzsa3, the other part just create
                     ! ddzs6 overdimension (distribution frdep) and
                     ! contribute to a new layer for ddzs5 (frdep distribution)

!!! B.Mengual (17/09/2015):
!!! Le depot de la vase se fait en commencant a melanger depuis la surface
!!! dans le cas ou un excedant de sables ou de graviers conduira forcement
!!! a la creation d'une nouvelle couche
!!! BUT : ne pas pieger de la vase par melange dans la couche ksmax-1 suite
!!!       a la creation d'une nouvelle couche

                     IF ((voldepgrv + voldepsan) .GT. 0.0_rsh) THEN

                  !!! Part de vase qui va etre melangee avec la future couche
                        ! On enleve les cas a cvolmaxmel pour etre coherent avec les ddzs1 et ddzs3
                        ! calcules avec cvolmaxsort
                   !!! Part of the mud that will be mixed with the future layer
                        ! We remove the cases with cvolmaxmel to be coherent with the ddzs1 and ddzs3
                        ! calculated with cvolmaxsort
                        dmasmud1 = MIN(masdepmud, (ddzs1 + ddzs3)*cfreshmud*(1 - cvolmaxsort))
                  !!! Part de vase melangee avec les depots en sables / graviers effectues
                  !!! au cours du pas de temps dans la couche ksmax
                        ! Meme commentaire
                   !!! Part of mud mixed with sand / gravel deposits
                   !!! during the time step in the ksmax layer
                        ! Even comment
                        dmasmud2 = MIN(masdepmud - dmasmud1, (dzsa3 - dzsa)*cfreshmud*(1 - cvolmaxsort))
                  !!! Part de vase melangee avec le sediment present initialement dans la couche ksmax
                   !!! Part of mud mixed with the sediment initially present in the ksmax layer
                        IF (((cvolinigrv + cvolinisan) .GT. 0.0_rsh) .and. (nv_mud > 0)) THEN
                           dmasmud3 = MIN(masdepmud - dmasmud1 - dmasmud2, &
                                          dzsa*(cfreshmud - cmudr)*(1 - cvolinigrv - cvolinisan), &
                                          (dzsa*(poro(ksmax, i, j) - poro_min) - dvolsan - dvolgrv)*ros(imud1))
                        END IF
                        dmasmud3 = MAX(0.0_rsh, dmasmud3)
                        dmasmud = dmasmud2 + dmasmud3
                  !!! Calcul de l excedant de vase a ajouter dans la futur couche une fois que tout a ete melange
                   !!! Calculation of the excess of mud to add in the future layer once everything has been mixed
                        dmasmud4 = masdepmud - dmasmud1 - dmasmud
                  !!! Calcul de l epaisseur totale de vase qui sera attribuee a la future couche
                  !!! Attention a ne pas confondre ddzs5 et dzsmud car une partie de ddzs5 sera melangee a lexcedant
                  !!! de sable gravier avant daccroitre lepaisseur de la couche
                   !!! Calculation of the total mud thickness to be attributed to the future layer
                   !!! Be careful not to confuse ddzs5 and dzsmud because a part of ddzs5 will be mixed with the excess
                   !!! of sand gravel before increasing the thickness of the layer
                        ddzs5 = (dmasmud4/cfreshmud) + (dmasmud1/cfreshmud)
                        ddzs6 = 0.0_rsh

                        !IF (dmasmud1+dmasmud2+dmasmud3+dmasmud4 .LT. masdepmud) THEN
                        !  print*,'*** BUG ***'
                        !  print*,'La somme des dmasmud est inferieure a masdepmud au point (i,j) : ',i,' ',j
                        !  print*,'dmasmud1,dmasmud2,dmasmud3,dmasmud4,masdepmud : ',dmasmud1,dmasmud2,dmasmud3,dmasmud4,masdepmud
                        !END IF

                        !IF (dmasmud1+dmasmud2+dmasmud3+dmasmud4 .GT. masdepmud) THEN
                        !  print*,'*** BUG ***'
                        !  print*,'La somme des dmasmud est superieure a masdepmud au point (i,j) : ',i,' ',j
                        !  print*,'dmasmud1,dmasmud2,dmasmud3,dmasmud4,masdepmud : ',dmasmud1,dmasmud2,dmasmud3,dmasmud4,masdepmud
                        !END IF

                     ELSE
                        IF (nv_mud > 0) THEN
                           dmasmud2 = MIN(masdepmud, &
                                          (dzsa3 - dzsa)*cfreshmud*(1 - cvolmaxsort), &
                                          dzsa*(poro(ksmax, i, j) - poro_min)*ros(imud1))
                           IF ((cvolinigrv + cvolinisan) .GT. 0.0_rsh) THEN
                              dmasmud3 = MIN(masdepmud - dmasmud2, &
                                             dzsa*(cfreshmud - cmudr)*(1 - cvolinigrv - cvolinisan), &
                                             (dzsa*(poro(ksmax, i, j) - poro_min))*ros(imud1))
                           END IF
                        END IF
                        dmasmud3 = MAX(0.0_rsh, dmasmud3)
                        dmasmud = dmasmud2 + dmasmud3

!                 ! une partie des vases dmasmud (avec repartition frdep)
!                 ! vient densifier l epaisseur dzsa3, l autre partie vient creer
!                 ! une surepaisseur ddzs6 (repartition frdep) et
!                 ! contribuer a une nouvelle couche pour ddzs5 (repartition frdep)
!                   ! some of the  mud dmasmud (with frdep distribution)
!                   ! just densify the thickness dzsa3, the other part just create
!                   ! ddzs6 overdimension (distribution frdep) and
!                   ! contribute to a new layer for ddzs5 (frdep distribution)
!                 IF(cvolinigrv >0.0_rsh .and. cvolinisan > 0.0_rsh) THEN
!                   ! mixture sand+gravel
!                   dmasmud=MIN(masdepmud,(dzsa3-dzsa)*cfreshmud*(1.0_rsh-cvolmaxmel))
!                   ! masse de vase qui s insere dans un melange
!                 ELSE IF ((cvolinisan > 0.0_rsh .AND. isand2>isand1) .OR. (cvolinigrv > 0.0_rsh .AND. igrav2>igrav1) ) THEN
!                   ! mixture sand or gravel
!                  dmasmud=MIN(masdepmud,(dzsa3-dzsa)*cfreshmud*(1.0_rsh-cvolmaxmel))  ! masse de vase qui s insere dans un melange
!                 ELSE
!                   ! one type of sediment
!                   dmasmud=MIN(masdepmud,(dzsa3-dzsa)*cfreshmud*(1.0_rsh-cvolmaxsort))  ! masse de vase qui s insere dans le gravier ou sable (1-cvolmaxsort)
!                 ENDIF

                        ddzs = (masdepmud - dmasmud)/cfreshmud
                        IF ((dzsa3 + ddzs) .LE. dzsmax(i, j)) THEN
                           ddzs5 = 0.0_rsh
                        ELSEIF (dzsa3 .GE. dzsmax(i, j)) THEN
                           ddzs5 = ddzs
                        ELSE
                           ddzs5 = dzsa3 + ddzs - dzsmax(i, j)
                        END IF
                        !ddzs5=max(0.0_rsh,dzsa3+ddzs-dzsmax(i,j))
                        ddzs6 = ddzs - ddzs5

                     END IF

                     masdepmud = ddzs5*cfreshmud

                     dzs(ksmax, i, j) = dzsa3 + ddzs6
                     dzsi = 1.0_rsh/dzs(ksmax, i, j)
                     DO iv = igrav1, igrav2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + (dvolgrv &
                                                                                   + ddzs2*cvolmaxsort)*frdep(iv))*dzsi
                     END DO
                     DO iv = isand1, isand2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + (dvolsan &
                                                                                   + ddzs4*cvolmaxsort)*frdep(iv))*dzsi
                     END DO
                     DO iv = imud1, imud2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + (dmasmud &
                                                                                   + ddzs6*cfreshmud)*frdep(iv))*dzsi
                     END DO

                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc == 0) THEN
                           ! its own settling velocity , totaly integrated in this layer
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + flx_w2s_loc(iv))/max(dzsmin, dzs(ksmax, i, j))
                           ! cancel the flx_w2s_loc (iv) so as not to add it to a new hypothetical layer above
                           flx_w2s_loc(iv) = 0.0_rsh
                        ELSE IF (ivp_assoc < isand1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      (dvolgrv + ddzs2*cvolmaxsort)*frdep(ivp_assoc))*dzsi
                        ELSE IF (ivp_assoc < imud1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      (dvolsan + ddzs4*cvolmaxsort)*frdep(ivp_assoc))*dzsi
                        ELSE
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa &
                                                      + flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      (dmasmud + ddzs6*cfreshmud)*frdep(ivp_assoc))*dzsi
                        END IF
                     END DO
                     k = ksmax
                     c_sedtot(k, i, j) = 0.0_rsh
                     cvolp = 0.0_rsh
                     DO iv = 1, nvpc
                        c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                        cvolp = cvolp + cv_sed(iv, k, i, j)/ros(iv)
                     END DO
                     poroa = poro(k, i, j)
                     poro(k, i, j) = 1.0_rsh - cvolp

                     !  dissolved variable in pore waters
                     !------------------------------------------
                     porewatera = poroa*dzsa
                     porewater = poro(k, i, j)*dzs(ksmax, i, j)
                     IF (porewater > porewatera) THEN
                        !input of pore water from water column
                        dzpoi = dzsi/poro(ksmax, i, j)
                        IF (l_diss_insed) THEN
                        DO iv = nvp + 1, nv_adv
                           fluxdissous = (porewater - porewatera)*cw_bottom_mustang(iv, i, j)
                           ! flux dissous ou flx_w2s  sera divise par dt qd pris en compte dans erosion, pour etre en quantite/m2/s
                           ! dissolved flux or flx_w2s will be divided by dt when taken into account in erosion, to be in quantity/m2/s                     cv_sed(iv,ksmax,i,j)=(cv_sed(iv,ksmax,i,j)*porewatera +fluxdissous)*dzpoi
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                           flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + fluxdissous
                        END DO
                        ! temperature and salinity
                        fluxdissous = (porewater - porewatera)*temp_bottom_mustang(i, j)
                        cv_sed(-1, ksmax, i, j) = (cv_sed(-1, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                        flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + fluxdissous
                        fluxdissous = (porewater - porewatera)*sal_bottom_mustang(i, j)
                        cv_sed(0, ksmax, i, j) = (cv_sed(0, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                        flx_w2s(0, i, j) = flx_w2s(0, i, j) + fluxdissous
                        END IF
                        IF (l_fluxwat_IWS) THEN
                           ! water flux
                           phieau_s2w(i, j) = phieau_s2w(i, j) + REAL((porewatera - porewater)*surf_cell(i, j), rlg)
                        END IF
                     ELSE
                        !output of pore-water to water column ; cvsed are inchanged
                        IF (l_diss_insed) THEN
                        DO iv = nvp + 1, nv_adv
                           flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + (porewater - porewatera)*cv_sed(iv, k, i, j)
                           ! flx_w2s will be divided by dt when taken into account in erosion, to be in quantity/m2/s
                           !cv_sed(iv,ksmax,i,j)=(cv_sed(iv,ksmax,i,j)*porewatera +fluxdissous)*dzpoi
                        END DO
                        ! temperature and salinity
                        flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + (porewater - porewatera)*cv_sed(-1, k, i, j)
                        flx_w2s(0, i, j) = flx_w2s(0, i, j) + (porewater - porewatera)*cv_sed(0, k, i, j)
                        END IF
                        IF (l_fluxwat_IWS) THEN
                           ! water flux
                           phieau_s2w(i, j) = phieau_s2w(i, j) + REAL((porewatera - porewater)*surf_cell(i, j), rlg)
                        END IF
                     END IF
                  END IF
               END IF

               ! case 1.2 or following 1.1: computation of remaining deposits
               ! -----------------------------------------------------------

               dzsgrv = 0.0_rsh
               dzssan = 0.0_rsh
               dzsmud = 0.0_rsh
               ! gravel deposition:
               ! ------------------
               IF (voldepgrv .GE. 0.0_rsh) THEN
                  dzsgrv = voldepgrv/cvolmaxsort
               END IF

               ! sand deposition:
               ! ----------------
               IF (voldepsan .GE. 0.0_rsh) THEN
                  dvolsan = MIN(voldepsan, dzsgrv*(cvolmaxmel - cvolmaxsort))
                  dzssan = (voldepsan - dvolsan)/cvolmaxsort
               END IF

               ! mud deposition:
               ! ---------------
               IF (masdepmud .GE. 0.0_rsh) THEN
                  dmasmud = MIN(masdepmud, (dzsgrv + dzssan)*cfreshmud*(1.0_rsh - cvolmaxmel))
                  dzsmud = (masdepmud - dmasmud)/cfreshmud
               END IF

               dzsnew = dzsgrv + dzssan + dzsmud

               IF (dzsnew .GT. 0.0_rsh) THEN

                  ! case 1.2 or following 1.1: possible creation of a new layer
                  ! ----------------------------------------------------------

                  !we choose to do the same test with or whithout consolidation.
                  !We will manage very small dzs in consolidation module
                  IF (ksmax == 0 .OR. l_consolid) THEN
                     dzskmanew = 0.0_rsh
                  ELSE
                     dzskmanew = dzs(ksmax, i, j) + dzsnew
                  END IF

#ifdef key_BLOOM_insed
                  ! change test because dzsnew ca not be to small if there are biological variables
                  ! if deposit of biological variables and no contitituve variables ==> /dzs => cvsed very big
                  dzskmanew = 0.0_rsh
#endif

                  ! creation only if dzsnew>dzsmin or if overtake dzsmax
                  IF (((dzsnew >= dzsmin .OR. dzskmanew > dzsmax(i, j)) .AND. ksdmax > 1) .OR. ksmax == 0) THEN

                     ! actual constitution of the new layer:
                     ! -------------------------------------
                     IF (ksmax .EQ. ksdmax) CALL mustang_merge_bottomlayers(i, j, ksmax)
                     dzsa = 0.0_rsh
                     ksmax = ksmax + 1
                     dzs(ksmax, i, j) = dzsnew
                     dzsi = 1.0_rsh/dzs(ksmax, i, j)
                     DO iv = igrav1, igrav2
                        cv_sed(iv, ksmax, i, j) = voldepgrv*frdep(iv)*dzsi
                     END DO
                     DO iv = isand1, isand2
                        cv_sed(iv, ksmax, i, j) = voldepsan*frdep(iv)*dzsi
                     END DO
                     DO iv = imud1, imud2
                        cv_sed(iv, ksmax, i, j) = masdepmud*frdep(iv)*dzsi
                     END DO

                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc .NE. 0) THEN
                           cv_sed(iv, ksmax, i, j) = flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                     cv_sed(ivp_assoc, ksmax, i, j)
                        ELSE IF (dzsnew > dzsmin) THEN
                           cv_sed(iv, ksmax, i, j) = flx_w2s_loc(iv)*dzsi
                        END IF
                     END DO
                     ! computing total concentration and porosity of the surf.layer:
                     ! -------------------------------------------------------------
                     k = ksmax
                     c_sedtot(k, i, j) = 0.0_rsh
                     cvolp = 0.0_rsh
                     DO iv = 1, nvpc
                        c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                        cvolp = cvolp + cv_sed(iv, k, i, j)/ros(iv)
                     END DO

                     poro(k, i, j) = 1.0_rsh - cvolp

                     !  dissolved variable in pore waters
                     !------------------------------------------
                     porewater = poro(k, i, j)*dzs(ksmax, i, j)
                     !input of pore water from water column
                     dzpoi = dzsi/poro(ksmax, i, j)
                     IF (l_diss_insed) THEN
                     DO iv = nvp + 1, nv_adv
                        cv_sed(iv, ksmax, i, j) = cw_bottom_mustang(iv, i, j)
                        flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + porewater*cw_bottom_mustang(iv, i, j)
                        ! flx_w2s will be divided by dt when taken into account in erosion, to be in quantity/m2/s
                        ! cv_sed(iv,ksmax,i,j)=(cv_sed(iv,ksmax,i,j)*porewatera +fluxdissous)*dzpoi
                     END DO
                     cv_sed(-1, ksmax, i, j) = temp_bottom_mustang(i, j)
                     flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + porewater*temp_bottom_mustang(i, j)
                     cv_sed(0, ksmax, i, j) = sal_bottom_mustang(i, j)
                     flx_w2s(0, i, j) = flx_w2s(0, i, j) + porewater*sal_bottom_mustang(i, j)
                     END IF
                     IF (l_fluxwat_IWS) THEN
                        ! water flux
                        phieau_s2w(i, j) = phieau_s2w(i, j) - REAL(porewater*surf_cell(i, j), rlg)
                     END IF
                  ELSE

                     ! as the new layer is too small, back to an increase of the surf. layer:
                     ! ----------------------------------------------------------------------
                     dzsa = dzs(ksmax, i, j)
                     dzs(ksmax, i, j) = dzs(ksmax, i, j) + dzsnew
                     dzsi = 1.0_rsh/dzs(ksmax, i, j)
                     DO iv = igrav1, igrav2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa &
                                                   + voldepgrv*frdep(iv))*dzsi
                     END DO
                     DO iv = isand1, isand2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa &
                                                   + voldepsan*frdep(iv))*dzsi
                     END DO
                     DO iv = imud1, imud2
                        cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa &
                                                   + masdepmud*frdep(iv))*dzsi
                     END DO

                     DO iv = nvpc + 1, nvp
                        ivp_assoc = irkm_var_assoc(iv)
                        IF (ivp_assoc == 0) THEN
                           ! its own settling velocity
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv))*dzsi

                        ELSE IF (ivp_assoc < isand1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      voldepgrv*frdep(ivp_assoc))*dzsi
                        ELSE IF (ivp_assoc < imud1) THEN
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      voldepsan*frdep(ivp_assoc))*dzsi
                        ELSE
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*dzsa + &
                                                      flx_w2s_loc(iv)/(flx_w2s_loc(ivp_assoc) + epsi30_mustang)* &
                                                      masdepmud*frdep(ivp_assoc))*dzsi
                        END IF
                     END DO

                     ! computing total concentration and porosity of the surf.layer:
                     ! -------------------------------------------------------------
                     k = ksmax
                     c_sedtot(k, i, j) = 0.0_rsh
                     cvolp = 0.0_rsh
                     DO iv = 1, nvpc
                        c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                        cvolp = cvolp + cv_sed(iv, k, i, j)/ros(iv)
                     END DO
                     poroa = poro(k, i, j)
                     poro(k, i, j) = 1.0_rsh - cvolp

                     !  dissolved variable in pore waters
                     !------------------------------------------
                     porewatera = poroa*dzsa
                     porewater = poro(k, i, j)*dzs(ksmax, i, j)
                     IF (porewater > porewatera) THEN
                        !input of pore water from water column
                        dzpoi = dzsi/poro(ksmax, i, j)
                        IF (l_diss_insed) THEN
                        DO iv = nvp + 1, nv_adv
                           fluxdissous = (porewater - porewatera)*cw_bottom_mustang(iv, i, j)
                           ! will be divided by dt when taken into account in erosion, to be in quantity/m2/s
                           cv_sed(iv, ksmax, i, j) = (cv_sed(iv, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                           flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + fluxdissous
                        END DO
                        ! salinity and temperature
                        fluxdissous = (porewater - porewatera)*temp_bottom_mustang(i, j)
                        cv_sed(-1, ksmax, i, j) = (cv_sed(-1, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                        flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + fluxdissous
                        fluxdissous = (porewater - porewatera)*sal_bottom_mustang(i, j)
                        cv_sed(0, ksmax, i, j) = (cv_sed(0, ksmax, i, j)*porewatera + fluxdissous)*dzpoi
                        flx_w2s(0, i, j) = flx_w2s(0, i, j) + fluxdissous
                        END IF
                        IF (l_fluxwat_IWS) THEN
                           ! water flux
                           phieau_s2w(i, j) = phieau_s2w(i, j) + REAL((porewatera - porewater)*surf_cell(i, j), rlg)
                        END IF
                     ELSE
                        !output of pore-water to water column ; cvsed are unchanged
                        IF (l_diss_insed) THEN
                        DO iv = nvp + 1, nv_adv
                           flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + (porewater - porewatera)*cv_sed(iv, k, i, j)
                           ! will be divided by dt when taken into account in erosion, to be in quantity/m2/s
                           ! cv_sed(iv,ksmax,i,j)=(cv_sed(iv,ksmax,i,j)*porewatera +fluxdissous)*dzpoi
                        END DO
                        ! salinity and temperature
                        DO iv = -1, 0
                           flx_w2s(iv, i, j) = flx_w2s(iv, i, j) + (porewater - porewatera)*cv_sed(iv, k, i, j)
                        END DO
                        END IF
                        IF (l_fluxwat_IWS) THEN
                           ! water flux
                           phieau_s2w(i, j) = phieau_s2w(i, j) + REAL((porewatera - porewater)*surf_cell(i, j), rlg)
                        END IF
                     END IF  !  porewater > porewatera
                  END IF  ! dwsnew > dzsmin

                  ! pour eviter l augmentation de l epaisseur de la couche de surface
                  IF (ksmax .LT. ksdmax .AND. ksmax > ksmi(i, j)) THEN
                     IF (dzs(ksmax, i, j) > dzsmax(i, j) + 5.0_rsh*dzsmin) THEN
                        dzs(ksmax + 1, i, j) = MIN(dzs(ksmax, i, j) - dzsmax(i, j), dzsmax(i, j))
                        dzs(ksmax, i, j) = dzs(ksmax, i, j) - dzs(ksmax + 1, i, j)
                        poro(ksmax + 1, i, j) = poro(ksmax, i, j)
                        cv_sed(:, ksmax + 1, i, j) = cv_sed(:, ksmax, i, j)
                        c_sedtot(ksmax + 1, i, j) = c_sedtot(ksmax, i, j)
                        ksmax = ksmax + 1
                     END IF
                  END IF

               END IF  ! dzsnew > 0

            ELSE   !

               ! case 2. : no deposition
               ! ***********************
               !      write(*,*)'no deposition ',i,j,fludep

               ! computing flx_w2s for dissolved var., to be used in the next time step:
               ! -----------------------------------------------------------------------
               IF (l_diss_insed) THEN
               DO iv = nvp + 1, nv_adv
                  flx_w2s(iv, i, j) = 0.0_rsh
               END DO
               flx_w2s(-1, i, j) = 0.0_rsh
               flx_w2s(0, i, j) = 0.0_rsh
               END IF

               ! accounting for possible deposition of non constitutive particulate variable:
               ! ----------------------------------------------------------------------------
               IF (ksmax .GE. ksmi(i, j)) THEN
                  DO iv = nvpc + 1, nvp
                     cv_sed(iv, ksmax, i, j) = cv_sed(iv, ksmax, i, j) + flx_w2s_loc(iv)/MAX(dzsmin, dzs(ksmax, i, j))
                  END DO
               ELSE
                  ! no sediment
                  DO iv = nvpc + 1, nvp

                     !**TODO** Check if this is to code in CROCO ??
                     !cw_bottom_mustang(iv,i,j)=cw_bottom_mustang(iv,i,j)                                        &
                     !             +flx_w2s_loc(iv)/(epn_bottom_mustang(i,j))
                     !iexchge_MPI_cvwat=1

                  END DO
               END IF

            END IF

            ! updating ksma ( ksmax can be modified in the routine)
            ksma(i, j) = ksmax

            IF (l_outsed_dzs_ksmax) var2D_dzs_ksmax(i, j) = dzs(ksmax, i, j)  ! dzs at sediment surface

         END DO  ! loop on i
      END DO    ! loop on j

   END SUBROUTINE sed_mustang_effdep_SEQUENTIAL

  !!==============================================================================
   SUBROUTINE mustang_merge_bottomlayers(i, j, ksmaxhere)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_merge_bottomlayers  ***
      !&E
      !&E ** Purpose : makes fusion of 2  layers of the sediment (at the bottom)
      !&E              when the max. number of layers is reached
      !&E              and updating of the sediment column
      !&E
      !&E ** Called by :  sed_effdep
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)     ::  i, j
      INTEGER, INTENT(INOUT)  ::  ksmaxhere

   !! * Local declarations
      INTEGER        ::  k, iv, ksmin, kk
      REAL(KIND=rsh) ::  dzsa, poroa, cvolp, dzsmax_bottloc
      REAL(KIND=rsh) ::  sommud, cvolgrvsan, poro_mud_new, crel_mud_new
      REAL(KIND=rsh) ::  dzspwi
   !!----------------------------------------------------------------------
   !! * Executable part

      ksmin = ksmi(i, j)
      kk = ksmin
      dzsmax_bottloc = dzsmax_bottom
      DO WHILE (dzs(kk, i, j) .GE. dzsmax_bottloc .AND. kk < ksmaxhere - nlayer_surf_sed)
         kk = kk + 1
         IF (kk == ksmaxhere - nlayer_surf_sed) THEN
            kk = ksmin
            dzsmax_bottloc = dzsmax_bottloc + dzsmax_bottom
         END IF
      END DO
      ! local evaluation of porosity as V1 in order to stay conservative:
      ! poroa is recomputed from cv_sed here (not read from the stored poro),
      ! same as old V2 always did. dzs is always the plain volume sum of the
      ! two merging layers, regardless of poro_option, and is never re-derived
      ! from the closure law below.
      cvolp = 0.0_rsh
      DO iv = 1, nvp
         cvolp = cvolp + cv_sed(iv, kk, i, j)*typart(iv)/ros(iv)
      END DO
      poroa = 1.0_rsh - cvolp
      dzsa = dzs(kk, i, j)
      dzs(kk, i, j) = dzs(kk, i, j) + dzs(kk + 1, i, j)
      cvolp = 0.0_rsh
      c_sedtot(kk, i, j) = 0.0_rsh
      DO iv = 1, nvp
         cv_sed(iv, kk, i, j) = (cv_sed(iv, kk, i, j)*dzsa + cv_sed(iv, kk + 1, i, j)*dzs(kk + 1, i, j))/dzs(kk, i, j)
         c_sedtot(kk, i, j) = c_sedtot(kk, i, j) + cv_sed(iv, kk, i, j)*typart(iv)
         cvolp = cvolp + cv_sed(iv, kk, i, j)*typart(iv)/ros(iv)
      END DO
      poro(kk, i, j) = 1.0_rsh - cvolp

      sommud = 0.0_rsh
      DO iv = imud1, imud2
         sommud = sommud + cv_sed(iv, kk, i, j)
      END DO
      cvolgrvsan = 0.0_rsh
      DO iv = igrav1, isand2
         cvolgrvsan = cvolgrvsan + cv_sed(iv, kk, i, j)/ros(iv)
      END DO
      crel_mud(kk, i, j) = sommud/(1.0_rsh - cvolgrvsan)
      crel_mud_new = crel_mud(kk, i, j)
      if (crel_mud(kk, i, j) == 0.0_rsh) then
         poro_mud_new = 0.0_rsh
      else
         poro_mud_new = 1.0_rsh - crel_mud(kk, i, j)/ros(1)
      end if

      ! poro intentionally stays this composition-derived value for every
      ! poro_option
      poro_mud(kk, i, j) = poro_mud_new

      IF (l_diss_insed) THEN
         ! dissolved variable in pore waters and water fluxes at the interface
         ! --------------------------------------------------------------------
         !  ==> only cv_sed
         !  ici on fait comme pour V1 pas d appel a mustang_eval_dissvar_IWSflux
         ! fusion of 2 layers ==> code 2
         dzspwi = 1.0_rsh/(dzs(kk, i, j)*poro(kk, i, j))
         DO iv = -1, 0
            cv_sed(iv, kk, i, j) = dzspwi*(cv_sed(iv, kk, i, j)*dzsa*poroa &
                                           + cv_sed(iv, kk + 1, i, j)*dzs(kk + 1, i, j)*poro(kk + 1, i, j))
         END DO
         DO iv = nvp + 1, nv_adv
            cv_sed(iv, kk, i, j) = dzspwi*(cv_sed(iv, kk, i, j)*dzsa*poroa &
                                           + cv_sed(iv, kk + 1, i, j)*dzs(kk + 1, i, j)*poro(kk + 1, i, j))
         END DO
      END IF

      DO k = kk + 1, ksmaxhere - 1
         dzs(k, i, j) = dzs(k + 1, i, j)
         poro(k, i, j) = poro(k + 1, i, j)
         poro_mud(k, i, j) = poro_mud(k + 1, i, j)
         crel_mud(k, i, j) = crel_mud(k + 1, i, j)
         c_sedtot(k, i, j) = c_sedtot(k + 1, i, j)
         DO iv = -1, nv_adv
            cv_sed(iv, k, i, j) = cv_sed(iv, k + 1, i, j)
         END DO
      END DO
      ksmaxhere = ksmaxhere - 1

   END SUBROUTINE mustang_merge_bottomlayers

!!==============================================================================
   SUBROUTINE sed_mustang_slipdepo(ifirst, ilast, jfirst, jlast)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_slipdepo  ***
      !&E
      !&E ** Purpose : computes slipping settling if slope bathy
      !&E
      !&E ** Description :
      !&E  arguments IN :
      !&E          loops : ifirst,ilast,jfirst,jlast
      !&E
      !&E   variables in  (mustang_com)      flx_w2s_sum
      !&E
      !&E   variables OUT: (mustang_com)
      !&E         flx_w2s_corip1,flx_w2s_corim1,flx_w2s_corjp1,flx_w2s_corjm1
      !&E         flx_w2s_corin
      !&E
      !&E ** Called by :  mustang_deposition
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)    :: ifirst, ilast, jfirst, jlast

   !! * Local declarations
      INTEGER                :: iv, i, j
      REAL(KIND=rsh)         :: cordepfluw, cordepflue, cordepflus, cordepflun
      REAL(KIND=rsh)         :: cordepflu
      REAL(KIND=rsh)         :: SLOPE_W, SLOPE_E, SLOPE_N, SLOPE_S

   !! * Executable part
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            IF (htot(i, j) > h0fond) THEN

               SLOPE_W = ((h(i - 1, j) - h(i, j))/om_r(i, j))
               SLOPE_E = ((h(i + 1, j) - h(i, j))/om_r(i, j))
               SLOPE_N = ((h(i, j + 1) - h(i, j))/on_r(i, j))
               SLOPE_S = ((h(i, j - 1) - h(i, j))/on_r(i, j))
               cordepfluw = max(0.0_rsh, slopefac*SLOPE_W)
               cordepflue = max(0.0_rsh, slopefac*SLOPE_E)
               cordepflus = max(0.0_rsh, slopefac*SLOPE_S)
               cordepflun = max(0.0_rsh, slopefac*SLOPE_N)
               cordepflu = cordepfluw + cordepflue + cordepflus + cordepflun
               IF (cordepflu .gt. 1.0_rsh) THEN
                  cordepfluw = cordepfluw/cordepflu
                  cordepflue = cordepflue/cordepflu
                  cordepflus = cordepflus/cordepflu
                  cordepflun = cordepflun/cordepflu
                  cordepflu = 1.0_rsh
               END IF
               DO iv = isand2 + 1, nvp
                  flx_w2s_corim1(iv, i, j) = cordepfluw*flx_w2s_sum(iv, i, j)*surf_cell(i, j)/surf_cell(i - 1, j)
                  flx_w2s_corip1(iv, i, j) = cordepflue*flx_w2s_sum(iv, i, j)*surf_cell(i, j)/surf_cell(i + 1, j)
                  flx_w2s_corjm1(iv, i, j) = cordepflus*flx_w2s_sum(iv, i, j)*surf_cell(i, j)/surf_cell(i, j - 1)
                  flx_w2s_corjp1(iv, i, j) = cordepflun*flx_w2s_sum(iv, i, j)*surf_cell(i, j)/surf_cell(i, j + 1)
                  flx_w2s_corin(iv, i, j) = -cordepflu*flx_w2s_sum(iv, i, j)
               END DO
            END IF

         END DO
      END DO

   END SUBROUTINE sed_mustang_slipdepo
    !!==============================================================================
   SUBROUTINE sed_mustang_Temperatur_in_sed(ifirst, ilast, jfirst, jlast, dt_true, dtinv)
!
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_Temperatur_in_sed ***
      !&E
      !&E ** Purpose : dynamic in sediment : processes of Temperature diffusion in sediment
      !&E
      !&E ** Description :
      !&E        arguments IN :
      !&E            dt_true : time step
      !&E            parameters :
      !&E
      !&E        variales OUT :
      !&E            fludiff : temperature flux at the water/sediment interface due to diffusion
      !&E
      !&E ** Called by :  mustang_update
      !&E
      !&E ** External calls :
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)            :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), INTENT(IN)      :: dtinv
      REAL(KIND=rlg), INTENT(IN)      :: dt_true

   !! * Local declarations
      INTEGER                                   :: i, j, k, iv, ksmin, ksmax
      REAL(KIND=rsh)                            :: somcmud, phi_surfsed, phi_bottsed
      REAL(KIND=rsh)                            :: mu0_tempsed, frmud, hsedloc
      !REAL(KIND=rsh),DIMENSION(ksdmin:ksdmax,-1:nv_adv)      :: difbio
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax)              :: aa, bb, cc, dd
      REAL(KIND=rsh)                                         :: hcrit, dzssdt
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax)               :: disvi, dzsiin

   !!----------------------------------------------------------------------
   !! * Executable part

      DO j = jfirst, jlast
         DO i = ifirst, ilast

            IF (ksma(i, j) .GE. ksmi(i, j) .AND. ksma(i, j) > 0) THEN

               ! memorization of the porosities, the volume of interstitial water
               ! the masses of dissolved substances
               ! and the thickness of the surface layer
               ! ----------------------------------------------------------
               DO k = ksmi(i, j), ksma(i, j) - 1
                  dzsiin(k) = 2.0_rsh/(dzs(k, i, j) + dzs(k + 1, i, j))
               END DO

               ksmax = ksma(i, j)
               ksmin = ksmi(i, j)

               !  IF(l_biodiffs ) THEN
               !     ! calculation of biodiffusion coef for temperature
               !     CALL sed_mustang_coefbioturb(i,j,difbio) !  To review to differentiate particulate and dissolved
               !  ENDIF

               hcrit = MAX(0.0_rsh, htot(i, j) - h0fond)
               disvi(:) = 0.0_rsh
               phi_surfsed = 0.0_rsh
               phi_bottsed = 0.0_rsh

               ! calculation of diffusion / biodiffusion rates in the sediment
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         !!!FG(28/06/2018) mu_tempsed = f(frmud) dans la couche de surface
               k = ksmax
               !frmud=0.0_rsh
               !somcmud=0.0_rsh
               !DO iv=imud1,imud2
               !    somcmud=somcmud+cv_sed(iv,k,i,j)
               !ENDDO
               !frmud=somcmud/c_sedtot(k,i,j)
               !mu0_tempsed=mu_tempsed1*frmud**2+mu_tempsed2*frmud+mu_tempsed3

               ! utiliser diffusivite thermique dans l eau et non dans le sediment
               ! eta : conductivite thermique de l eau = 0.8
               ! chp = capacite calorifique de l eau
!         disvi(ksmax)=0.8_rsh/(min(epdifi,htot(i,j))+epsilon_mustang)/(chp*roswat_bot(i,j))
               disvi(ksmax) = 0.8_rsh/(min(epdifi, htot(i, j)) + epsilon_mustang)/(Cp*roswat_bot(i, j))
               disvi(ksmax) = disvi(ksmax)*hcrit/(hcrit + epsilon_mustang)
               hsedloc = 0.0_rsh
               DO k = ksmin, ksmax - 1
                  hsedloc = hsedloc + dzs(k, i, j)
                  ! calcul de la diffusivite thermique dans le sediment
               !!!FG(28/06/2018) mu_tempsed = f(frmud) dans chaque couche
                  frmud = 0.0_rsh
                  somcmud = 0.0_rsh
                  DO iv = imud1, imud2
                     somcmud = somcmud + cv_sed(iv, k, i, j)
                  END DO
                  frmud = somcmud/c_sedtot(k, i, j)
                  mu0_tempsed = mu_tempsed1*frmud**2 + mu_tempsed2*frmud + mu_tempsed3
                  !mu0_tempsed=mu_tempsed3
               !!!FG(29/06/2018)mu_tempsedk=mu0_tempsed
                  ! formulation en fonction de la tortuosite Dsed=Dpure/Tortuosite^2
                  ! tortuosite fontion de la porosite (eq 4.120)
                  ! in Boudreau 1997 p 132 ! totuosity^2=1-log(poro^2)
               !!!FG(29/06/2018)disvi(k,-1)=(mu_tempsedk/(1.0_rsh-2.0_rsh*LOG(poro(k,i,j)))+difbio(k,-1))*dzsiin(k)
                  !disvi(k)=(mu0_tempsed/(1.0_rsh-2.0_rsh*LOG(poro(k,i,j))))*dzsiin(k)
                  disvi(k) = mu0_tempsed*dzsiin(k)
               END DO

               hsedloc = hsedloc + dzs(ksmax, i, j)
               phi_surfsed = phitemp_s(i, j)*dtinv
               IF (hsedloc > 0.0_rsh) phi_bottsed = MAX(0.0_rsh, &
                                                        MIN(phi_surfsed, &
                                                            phi_surfsed*(epsedmax_tempsed - hsedloc)*(epsedmin_tempsed/hsedloc)))
               ! end of cumul : reset phitemp_s (si pas le meme pas de temps , mais ici on a le meme dt_true)
               phitemp_s(i, j) = 0.0_rsh

               iv = -1
               IF (ksmax > ksmin) THEN
!
                  !cas ou il y a plusieurs couches:
                  !--------------------------------
                  !coefficients de la matrice

                  k = ksmin
                  dzssdt = dzs(k, i, j)*dtinv
                  aa(k) = 0.0_rsh
                  bb(k) = dzssdt + disvi(k)
                  cc(k) = -disvi(k)
                  dd(k) = cv_sed(iv, k, i, j)*dzs(k, i, j)*dtinv - phi_bottsed

                  DO k = ksmin + 1, ksmax - 1
                     dzssdt = dzs(k, i, j)*dtinv
                     aa(k) = -disvi(k - 1)
                     bb(k) = dzssdt + disvi(k - 1) + disvi(k)
                     cc(k) = -disvi(k)
                     dd(k) = cv_sed(iv, k, i, j)*dzs(k, i, j)*dtinv
                  END DO

                  k = ksmax
                  aa(k) = -disvi(k - 1)
                  bb(k) = dzs(k, i, j)*dtinv + disvi(k - 1) + disvi(k)
                  cc(k) = 0.0_rsh
                  fludif(iv, i, j) = disvi(k)*temp_bottom_mustang(i, j)
                  dd(k) = cv_sed(iv, k, i, j)*dzs(k, i, j)*dtinv + fludif(iv, i, j) + phi_surfsed
!
                  !resolution du systeme tridiagonal
                  dd(1) = dd(1)/bb(1)
                  DO k = ksmin + 1, ksmax
                     bb(k) = bb(k) - aa(k)*cc(k - 1)/bb(k - 1)
                     dd(k) = (dd(k) - aa(k)*dd(k - 1))/bb(k)
                  END DO
                  cv_sed(iv, ksmax, i, j) = dd(ksmax)
                  DO k = ksmax - 1, ksmin, -1
                     cv_sed(iv, k, i, j) = dd(k) - cc(k)*cv_sed(iv, k + 1, i, j)/bb(k)
                  END DO

                  !  flux d echange a l interface eau/sediment: TEMPERATURE
                  !  -------------------------------------------------------
                  !  fludif est le flux par diffusion a l interface, >0 vers le bas  ==> M/m2
                  fludif(iv, i, j) = &
                     (fludif(iv, i, j) - disvi(ksmax)*cv_sed(iv, ksmax, i, j))*REAL(dt_true, rsh)

               ELSE
!
                  !cas ou il n y a qu une couche (ksmax=ksmin): TEMPERATURE
                  !--------------------------------------------

                  k = ksmax
                  IF (dzs(k, i, j) > dzsmin) THEN
                     fludif(iv, i, j) = disvi(k)*temp_bottom_mustang(i, j)
                     cv_sed(iv, k, i, j) = &
                        (cv_sed(iv, k, i, j)*dzs(k, i, j) + fludif(iv, i, j)*REAL(dt_true, rsh) &
                         + phi_surfsed - phi_bottsed) &
                        /(dzs(k, i, j) + (disvi(k))*REAL(dt_true, rsh))
                     fludif(iv, i, j) = &
                        (fludif(iv, i, j) - disvi(ksmax)*cv_sed(iv, ksmax, i, j))*REAL(dt_true, rsh)

                  ELSE
                     fludif(iv, i, j) = 0.0_rsh
                     cv_sed(iv, k, i, j) = temp_bottom_mustang(i, j)
                  END IF

               END IF
!
            ELSE
               phitemp_s(i, j) = 0.0_rsh
            END IF    ! test if existence sediment

       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       !!!!!!!!!!!!   END OF DYNAMIC PROCESS IN SEDIMENT                !!
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Modif Martin : temperature du sediment = temperature de la maille de fond
            cv_sed(-1, :, i, j) = temp_bottom_mustang(i, j)
            fludif(-1, i, j) = 0
            ! ---------
         END DO
      END DO

   END SUBROUTINE sed_mustang_Temperatur_in_sed
!!==============================================================================
   SUBROUTINE sed_mustang_consol_diff_bioturb(ifirst, ilast, jfirst, jlast, &
                                              saliref_lin, temperef_lin, dt_true)
!
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_consol_diff_bioturb ***
      !&E
      !&E ** Purpose : dynamic in sediment : processes of consolidation
      !&E                   and/or diffusion and/or bioturbation
      !&E
      !&E ** Description :
      !&E        arguments IN :
      !&E            dt_true : time step
      !&E            parameters : saliref_lin,temperef_lin
      !&E
      !&E        variales OUT :
      !&E            phieau_s2w : water flux at the interface water/sediment due to consolidation
      !&E                        (in m3 water exchanged during consolidation time step)
      !&E            fluconsol : substance flux at the  interface water/sediment due to consolidation
      !&E            fludiff : substance flux de substance at the  interface water/sediment due to diffusion
      !&E            +  sediment changed  (cv_sed, poro, dzs, ksma.. modified)
      !&E
      !&E ** Called by :  mustang_update
      !&E
      !&E ** External calls :
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)            :: ifirst, ilast, jfirst, jlast
      REAL(KIND=rsh), INTENT(IN)      :: saliref_lin, temperef_lin
      REAL(KIND=rlg), INTENT(IN)      :: dt_true

   !! * Local declarations
      INTEGER                                   :: i, j, k, iv, ksmin, ksmax, celldry, ksmaxa, kp, kl, nv_use2, ivv
      REAL(KIND=rsh)                            :: volpwa_tot, volpwnv_tot, volpwk, roro, dt_sed_inv, dtsdzs, &
                                                   sigmadjge, somdeltaro, halfmaslayer, somcsan, somcgrav, &
                                                   somcmud, cvolp, rapcsed, csednew, poroam1, poroa, &
                                                   dzsa, dzsam1, dzsisu, rowinv, dtsdzsmin, &
                                                   volak, volakm1, vola, vola_inv, ksmax_turb_part, ksmax_turb_diss
      !REAL(KIND=rsh)                            :: dvol,dvol_fusion
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax) :: volpwak, stateconsol, permeab, sigmapsg, &
                                                  poroin, dzsiin, loadograv, sed_rate, hinder, cseda, poroanc
      REAL(KIND=rsh), DIMENSION(ksdmin - 1:ksdmax) :: winter
      REAL(KIND=rlg)                            :: dt_sed_cor, dt_sed_eff, dtrest, dtiter
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax, -1:nv_adv)      :: difbio
      REAL(KIND=rsh), DIMENSION(nvp + 1, ksdmin:ksdmax)           :: cvsednew
      !  REAL(KIND=rsh),DIMENSION(-1:nv_adv)                    :: flu_fusion
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax)              :: aa, bb, cc, dd
      REAL(KIND=rsh)                                         :: hcrit, dzssdt, xdifs1b
      REAL(KIND=rsh)                                         :: Sc, p, mu, nu, D0
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax, 0:nv_adv - nvp) :: disvi
      REAL(KIND=rsh), DIMENSION(0:nv_adv - nvp)                :: conc_bottom
      REAL(KIND=rsh)                   :: cv_sed_tot, mass_tot, sommud, cvolgrvsan
      REAL(KIND=rsh), DIMENSION(1:nvpc) :: frac_sed
      REAL(KIND=rsh), DIMENSION(1:nvp)  :: mass_sed
      LOGICAL                                                :: l_continue_substep
   !!----------------------------------------------------------------------
   !! * Executable part
      nv_use2 = nv_adv

      IF (time .GE. tstart_dyninsed .AND. time .GE. t_dyninsed) THEN

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!! INTERNAL DYNAMICS INTO THE SEDIMENT   !!!!!!
      !!!!  CONSOLIDATION/BIOTURBATION/DIFFUSION  !!!!!!
      !!!!  UPDATE ALL dt_dyninsed                !!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         dt_sed_cor = MAX(dt_dyninsed, dt_true)
         dt_sed_eff = dt_sed_cor + (time - t_dyninsed)
         dt_sed_inv = 1.0_rsh/REAL(dt_sed_eff, rsh)
         IF (l_fluxwat_IWS) phieau_s2w_consol(:, :) = 0.0_rsh

         DO j = jfirst, jlast
            DO i = ifirst, ilast
               difbio(ksdmin:ksdmax, -1:nv_adv) = 0.0_rsh
               poroin(ksdmin:ksdmax) = 0.0_rsh
               volpwak(:) = 0.0_rsh
               IF (ksma(i, j) .GE. ksmi(i, j) .AND. ksma(i, j) > 0) THEN
                  celldry = 0
                  IF (htot(i, j) .LE. h0fond) celldry = 1

                  ! memorization of the porosities, the volume of interstitial water
                  ! the masses of dissolved substances
                  ! and the thickness of the surface layer
                  ! ----------------------------------------------------------
                  volpwak(ksma(i, j)) = poro(ksma(i, j), i, j)*dzs(ksma(i, j), i, j)
                  volpwa_tot = volpwak(ksma(i, j))
                  poroin(ksma(i, j)) = poro(ksma(i, j), i, j)
                  DO k = ksmi(i, j), ksma(i, j) - 1
                     dzsiin(k) = 2.0_rsh/(dzs(k, i, j) + dzs(k + 1, i, j))
                     poroin(k) = 0.5_rsh*(poro(k + 1, i, j) + poro(k, i, j))
                     volpwak(k) = poro(k, i, j)*dzs(k, i, j)
                     volpwa_tot = volpwa_tot + volpwak(k)
                  END DO

                  winter(:) = 0.0_rsh

                  ksmax = ksma(i, j)
                  ksmin = ksmi(i, j)

         !!! calculating the density of interstitial water
                  ! it is assumed to be equal to the density of the water at the bottom of the water column
                  ! if there is no water, the salinity and temperature are not known
                  ! if l_diss_insed is .false., temp and sal are not calculated in the sediment
                  ! and are false (= valmanq) in the new layers
                  IF (celldry == 1) THEN
                     ! no water
                     !  density estimated from the bottom sediment layer or surface sediment layer
                     IF (.NOT. l_diss_insed) THEN
                        !roro=(rho0*(1.0_rsh+0.0008_rsh*(cv_sed(0,1,i,j)-saliref_lin)  &
                        !                            -0.00016_rsh*(cv_sed(-1,1,i,j)-temperef_lin)))
                        roro = rho0
                     ELSE
                        roro = (rho0*(1.0_rsh + 0.0008_rsh*(cv_sed(0, ksmax, i, j) - saliref_lin) &
                                      - 0.00016_rsh*(cv_sed(-1, ksmax, i, j) - temperef_lin)))
                     END IF
                  ELSE
                     roro = roswat_bot(i, j)
                  END IF
                  rowinv = 1.0_rsh/roro

                  sed_rate(ksdmin:ksdmax) = 0.0_rsh
                  hinder(ksdmin:ksdmax) = 0.0_rsh
                  !dvol=0.0_rsh
                  !dvol_fusion=0.0_rsh
                  volak = 0.0_rsh
                  volakm1 = 0.0_rsh

                  dtrest = dt_sed_eff

                  ! test : to avoid to much computation, we do a single call for estimate particulate and dissolved mixing coef
                  ! even if there is consolidation processes with varying concentrations
                  IF (l_bioturb) THEN
                     ksmax_turb_part = ksmax
                     CALL sed_mustang_coefbioturb_part(i, j, difbio) !  To review to differentiate particulate mixing coef
                  END IF
                  IF (l_diss_insed .AND. l_biodiffs) THEN
                     ksmax_turb_diss = ksmax
                     CALL sed_mustang_coefbioturb_diss(i, j, difbio) !  To review to differentiate dissolved mixing coef
                  END IF

                  l_continue_substep = .TRUE.
                  DO WHILE (l_continue_substep)

                     cseda(:) = 0.0_rsh
                     DO k = ksmin, ksmax
                        cseda(k) = c_sedtot(k, i, j)
                     END DO

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !!!!!!!!!!!  CONSOLIDATION OR BIOTURBATION  !!!!!!!!!!!
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                     dtiter = MIN(dtrest, subdt_consol)

                     IF (l_consolid .OR. l_bioturb) THEN

         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         !!!!!!!!!!!  CONSOLIDATION   !!!!!!!!!!!
         !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                        IF (l_consolid .AND. ksma(i, j) > ksmi(i, j)) THEN

                           ! computation of permeability, effective stress and hydraulic load
                           ! ----------------------------------------------------------------
                           CALL sed_mustang_constitutivrel(i, j, stateconsol, permeab, sigmapsg)

                           sigmadjge = 0.0_rsh
                           DO k = ksmax, ksmin, -1
                              somdeltaro = 0.0_rsh
                              DO iv = 1, nvpc
                                 ! rosmrowsros=(ros-row)/ros
                                 somdeltaro = somdeltaro + cv_sed(iv, k, i, j)*rosmrowsros(iv)
                              END DO
                              halfmaslayer = .5*dzs(k, i, j)*somdeltaro
                              sigmadjge = sigmadjge + halfmaslayer
                              ! loadograv: excess of interstitial water pressure in the middle of the layer
                              ! sigmadjge: sigma unseparated (without the share of water)
                              ! sigmapsg: effective stress (transmitted from grain to grain)
                              loadograv(k) = MAX(0.0_rsh, sigmadjge - sigmapsg(k))

                              IF (l_outsed_consolidation) THEN
                                 var3Dksed_loadograv(k, i, j) = loadograv(k)
                                 var3Dksed_permeab(k, i, j) = permeab(k)
                                 var3Dksed_sigmapsg(k, i, j) = sigmapsg(k)
                                 var3Dksed_sigmadjge(k, i, j) = sigmadjge
                                 var3Dksed_stateconsol(k, i, j) = stateconsol(k)
                              END IF

                              ! total weight of all layers above layer k
                              sigmadjge = sigmadjge + halfmaslayer
                           END DO

                           ! computing new concentrations from mass conservation
                           !  only particulate variables are modified during consolidation
                           ! ---------------------------------------------------
                           k = ksmin
                           !sed_rate : advection speed of mud particles
                           !  Darcy's law
                           ! stateconsol : state of consolidation indicator
                           sed_rate(k) = -rowinv*(permeab(k + 1) + permeab(k)) &
                                         *MIN(0.0_rsh, loadograv(k + 1) - loadograv(k))*stateconsol(k) &
                                         /(dzs(k + 1, i, j) + dzs(k, i, j))
                           somcgrav = 0.0_rsh
                           DO iv = igrav1, igrav2
                              somcgrav = somcgrav + cv_sed(iv, k, i, j)
                           END DO
                           somcsan = 0.0_rsh
                           DO iv = isand1, isand2
                              somcsan = somcsan + cv_sed(iv, k, i, j)
                           END DO
                           somcmud = 0.0_rsh
                           DO iv = imud1, imud2
                              somcmud = somcmud + cv_sed(iv, k, i, j)
                           END DO
                           ! hinder: shackling sand / gravel (dimensionless) between 0 and 1
                           ! WARNING: homogeneous ros hypothesis whatever the type of sediment
                           ! obstruction by the too much vase which prevents the segregation sand / vase (1st term)
                           ! obstructed by too much sand that does not allow the passage between the grains (2nd term)
                           hinder(k) = (MAX(0.0_rsh, MIN(1.0_rsh - somcmud/(1 - (somcsan + somcgrav)/ros(1))/csegreg, &
                                                         1.0_rsh - (somcsan + somcgrav)/csandseg)))**4.65_rsh

                           IF (l_outsed_consolidation) THEN
                              var3Dksed_hinder(k, i, j) = hinder(k)
                              var3Dksed_sed_rate(k, i, j) = sed_rate(k)
                           END IF

                           DO k = ksmin + 1, ksmax - 1

                              sed_rate(k) = -rowinv*(permeab(k + 1) + permeab(k)) &
                                            *MIN(0.0_rsh, loadograv(k + 1) - loadograv(k))*stateconsol(k) &
                                            /(dzs(k + 1, i, j) + dzs(k, i, j))
                              somcgrav = 0.0_rsh
                              DO iv = igrav1, igrav2
                                 somcgrav = somcgrav + cv_sed(iv, k, i, j)
                              END DO
                              somcsan = 0.0_rsh
                              DO iv = isand1, isand2
                                 somcsan = somcsan + cv_sed(iv, k, i, j)
                              END DO
                              somcmud = 0.0_rsh
                              DO iv = imud1, imud2
                                 somcmud = somcmud + cv_sed(iv, k, i, j)
                              END DO
                              hinder(k) = (MAX(0.0_rsh, MIN(1.0_rsh - somcmud/(1 - (somcsan + somcgrav)/ros(1))/csegreg, &
                                                            1.0_rsh - (somcsan + somcgrav)/csandseg)))**4.65_rsh
                           END DO

                           k = ksmax
                           dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)

                           IF (l_outsed_consolidation) var3Dksed_dtsdzs(k, i, j) = dtsdzs

                           ! implicit scheme decentred upstream -cv_sed(k+1) known just before, so implicit
                           DO iv = igrav1, isand2
                              cv_sed(iv, ksmax, i, j) = cv_sed(iv, ksmax, i, j) &
                                                        /(1.0_rsh + dtsdzs*MAX(sed_rate(ksmax - 1), hinder(ksmax - 1)*ws_sand(iv)))
                           END DO
                           DO iv = imud1, nvp
                              cv_sed(iv, ksmax, i, j) = cv_sed(iv, ksmax, i, j)/(1.0_rsh + dtsdzs*sed_rate(ksmax - 1))
                           END DO
                           IF (l_diss_insed) THEN
                              cv_sed(-1, ksmax, i, j) = cv_sed(-1, ksmax, i, j)/(1.0_rsh + dtsdzs*sed_rate(ksmax - 1))
                           END IF
                           DO k = ksmax - 1, ksmin + 1, -1
                              dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)

                              IF (l_outsed_consolidation) var3Dksed_dtsdzs(k, i, j) = dtsdzs

                              DO iv = igrav1, isand2
                                 cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j) + dtsdzs*MAX(sed_rate(k), ws_sand(iv)* &
                                                                                         hinder(k))*cv_sed(iv, k + 1, i, j)) &
                                                       /(1.0_rsh + dtsdzs*MAX(sed_rate(k - 1), hinder(k - 1)*ws_sand(iv)))
                              END DO
                              DO iv = imud1, nvp
                                 cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j) + dtsdzs*sed_rate(k)*cv_sed(iv, k + 1, i, j)) &
                                                       /(1.0_rsh + dtsdzs*sed_rate(k - 1))
                              END DO
                              IF (l_diss_insed) THEN
                                 cv_sed(-1, k, i, j) = (cv_sed(-1, k, i, j) + dtsdzs*sed_rate(k)*cv_sed(-1, k + 1, i, j)) &
                                                       /(1.0_rsh + dtsdzs*sed_rate(k - 1))
                              END IF
                           END DO
                           k = ksmin
                           dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)

                           IF (l_outsed_consolidation) var3Dksed_dtsdzs(k, i, j) = dtsdzs

                           DO iv = igrav1, isand2
                              cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j) + &
                                                     dtsdzs*MAX(sed_rate(k), ws_sand(iv)*hinder(k))*cv_sed(iv, k + 1, i, j))
                           END DO
                           DO iv = imud1, nvp
                              cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j) + dtsdzs*sed_rate(k)*cv_sed(iv, k + 1, i, j))
                           END DO
                           IF (l_diss_insed) THEN
                              cv_sed(-1, k, i, j) = (cv_sed(-1, k, i, j) + dtsdzs*sed_rate(k)*cv_sed(-1, k + 1, i, j))
                           END IF

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            !!!!!!!!!!!  UPDATE OF PARTICULATE CONCENTRATIONS           !!!!!!!!!!!
            !!!!!!!!!!!       AFTER CONSOLIDATION                       !!!!!!!!!!!
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                           ! computing new concentrations/porosities :
                           DO k = ksmin, ksmax
                              c_sedtot(k, i, j) = 0.0_rsh
                              cvolp = 0.0_rsh
                              DO iv = 1, nvpc
                                 c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                                 cvolp = cvolp + cv_sed(iv, k, i, j)/ros(iv)
                              END DO
                              poro(k, i, j) = 1.0_rsh - cvolp

!!! BM :  on verifiera a la fin du dt consol les caracteristiques de notre couche
!        --> pourra aboutir a un calcul de nouvelle porosite et donc a une actualisation de lepaisseur
!           de la couche en cas d un resultat juge  non coherent
                              ! poro_min is now the universal consolidation floor, used
                              ! regardless of poro_option (1/2/3) - see its declaration in
                              ! mustang_com.F90 for why this replaced the old ad hoc
                              ! 1-cvolmaxmel-0.01 threshold that used to apply here
                              IF (poro(k, i, j) .LT. poro_min) THEN
                                 poro(k, i, j) = poro_min
                !!! CAUTION: we assume that ros is identical regardless of the particles
                                 csednew = ros(1)*(1.0_rsh - poro_min)

                                 rapcsed = csednew/c_sedtot(k, i, j)
                                 DO iv = 1, nvp
                                    cv_sed(iv, k, i, j) = cv_sed(iv, k, i, j)*rapcsed
                                 END DO
                                 IF (l_diss_insed) THEN
                                    cv_sed(-1, k, i, j) = cv_sed(-1, k, i, j)*rapcsed
                                 END IF
                                 c_sedtot(k, i, j) = csednew
                                 dzs(k, i, j) = dzs(k, i, j)/rapcsed
                              END IF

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
                                 poro_mud(k, i, j) = 0.0_rsh
                              ELSE
                                 poro_mud(k, i, j) = 1.0_rsh - crel_mud(k, i, j)/ros(1)
                              END IF

                           END DO

                           ! again calculation for ksmax because we vary dzs in the surface layer
                           ! we lost material but c_sedtot remains constant => dzs change
                           k = ksmax
                           ! guard against a near-empty surface layer (c_sedtot ~ 0), which
                           ! would otherwise divide dzs down to ~0 below and blow up the
                           ! cv_sed renormalisation that follows - eliminate the layer instead
                           IF (c_sedtot(k, i, j) .GT. 1.e-20) THEN
                              dzsa = dzs(k, i, j)
                              dzs(k, i, j) = c_sedtot(k, i, j)*dzsa/cseda(k)
                              cvolp = 0.0_rsh
                              c_sedtot(k, i, j) = 0.0_rsh
                              DO iv = 1, nvp
                                 cv_sed(iv, k, i, j) = cv_sed(iv, k, i, j)*dzsa/dzs(k, i, j)
                                 c_sedtot(k, i, j) = c_sedtot(k, i, j) + typart(iv)*cv_sed(iv, k, i, j)
                                 cvolp = cvolp + typart(iv)*cv_sed(iv, k, i, j)/ros(iv)
                              END DO
                              IF (l_diss_insed) THEN
                                 cv_sed(-1, k, i, j) = cv_sed(-1, k, i, j)*dzsa/dzs(k, i, j)
                              END IF
                              ! in the case where ros is homogeneous whatever the type of sediment,
                              ! poro should remain unchanged too
                              poro(k, i, j) = 1.0_rsh - cvolp
                           ELSE
                              ksmax = MAX(1, ksmax - 1)
                           END IF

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
                              poro_mud(k, i, j) = 0.0_rsh
                           ELSE
                              poro_mud(k, i, j) = 1.0_rsh - crel_mud(k, i, j)/ros(1)
                           END IF

                           ! put in comment because useless
                           ! if(porosity too small (<32%), it is increased until (1.0_rsh-cvolmaxmel):
                           !IF(poro(k,i,j) < 1.0_rsh-cvolmaxmel-0.01_rsh)THEN
                           !   poro(k,i,j)=1.0_rsh-cvolmaxmel
                           !   !!! ATTENTION : on suppose ros identique quelque soit les particules
                           !   csednew=ros(1)*cvolmaxmel
                           !   rapcsed=csednew/c_sedtot(k,i,j)
                           !   DO iv=1,nvp
                           !     cv_sed(iv,k,i,j)=cv_sed(iv,k,i,j)*rapcsed
                           !   ENDDO
                           !   c_sedtot(k,i,j)=csednew
                           !   dzs(k,i,j)=dzs(k,i,j)/rapcsed
                           !ENDIF

                           ksmaxa = ksmax
                           DO k = ksmaxa, ksmin + 1, -1
                   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                   !!!  FUSION OF 2 LAYERS IF TOO FINE OR TOO LITTLE MATERIAL        !!!!!
                   !!! (HYP : csed_tot of bottom layer is unchanged )                !!!!!
                   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                              IF (c_sedtot(k, i, j) .LE. csedmin .OR. dzs(k, i, j) .LE. dzsmin) THEN

                                 ! state of the layer before fusion
                                 dzsa = dzs(k, i, j)
                                 dzsam1 = dzs(k - 1, i, j)
                                 poroam1 = poro(k - 1, i, j)
                                 poroa = poro(k, i, j)

                                 ! csed_tot(k-1) Cste : l epaisseur de la couche k-1 n est donc pas la somme des deux epaisseurs.
                                 !dzs(k-1,i,j)=(dzsam1*c_sedtot(k-1,i,j)+c_sedtot(k,i,j)*dzsa)   &
                                 !             /c_sedtot(k-1,i,j)

                                 ! ou autre hypothese pour conserver eau et variables dissoutes
                                 ! csed_tot non cste mais volume d eau et quantite de particules restent constantes
                                 dzs(k - 1, i, j) = dzsam1 + dzsa
                                 dzsisu = 1.0_rsh/dzs(k - 1, i, j)

                                 c_sedtot(k - 1, i, j) = 0.0_rsh
                                 cvolp = 0.0_rsh
                                 DO iv = 1, nvp
                                    cv_sed(iv, k - 1, i, j) = (cv_sed(iv, k, i, j)*dzsa + &
                                                               cv_sed(iv, k - 1, i, j)*dzsam1)*dzsisu
                                    c_sedtot(k - 1, i, j) = c_sedtot(k - 1, i, j) + cv_sed(iv, k - 1, i, j)*typart(iv)
                                    cvolp = cvolp + cv_sed(iv, k - 1, i, j)*typart(iv)/ros(iv)
                                 END DO
                                 poro(k - 1, i, j) = 1.0_rsh - cvolp
                                 IF (l_diss_insed) THEN
                                    cv_sed(-1, k - 1, i, j) = (cv_sed(-1, k, i, j)*dzsa + cv_sed(-1, k - 1, i, j)*dzsam1)*dzsisu
                                 END IF
                                 sommud = 0.0_rsh
                                 DO iv = imud1, imud2
                                    sommud = sommud + cv_sed(iv, k - 1, i, j)
                                 END DO
                                 cvolgrvsan = 0.0_rsh
                                 DO iv = igrav1, isand2
                                    cvolgrvsan = cvolgrvsan + cv_sed(iv, k - 1, i, j)/ros(iv)
                                 END DO
                                 crel_mud(k - 1, i, j) = sommud/(1.0_rsh - cvolgrvsan)
                                 IF (crel_mud(k - 1, i, j) == 0.0_rsh) THEN
                                    poro_mud(k - 1, i, j) = 0.0_rsh
                                 ELSE
                                    poro_mud(k - 1, i, j) = 1.0_rsh - crel_mud(k - 1, i, j)/ros(1)
                                 END IF
                                 volak = poroa*dzsa
                                 volakm1 = poroam1*dzsam1
                                 vola = volak + volakm1

                                 ! put in comment because useless
                                 ! if(porosity too small (<32%), it is increased until (1.0_rsh-cvolmaxmel):
                                 !IF(poro(k-1,i,j) < 1.0_rsh-cvolmaxmel-0.01_rsh)THEN
                                 !  poro(k-1,i,j)=1.0_rsh-cvolmaxmel
                !!!! ATTENTION : on suppose ros identique quelque soit les particules
                                 !  csednew=ros(1)*cvolmaxmel
                                 !  rapcsed=csednew/c_sedtot(k-1,i,j)
                                 !  DO iv=1,nvp
                                 !    cv_sed(iv,k-1,i,j)=cv_sed(iv,k-1,i,j)*rapcsed
                                 !  ENDDO
                                 !  c_sedtot(k-1,i,j)=csednew
                                 !  dzs(k-1,i,j)=dzs(k-1,i,j)/rapcsed
                                 !ENDIF

                                 ! calcul des flux d eau et de matiere dissoute dus a la fusion des deux couches
                                 ! dvol_fusion  en m3/m2;
                                 !dvol=vola-poro(k-1,i,j)*dzs(k-1,i,j)
                                 !dvol_fusion=dvol +dvol_fusion

                                 IF (l_diss_insed) THEN
                  !! ici pas d appel a routine mustang_eval_dissvar_IWSflux
                  !! on fait pareil qu en V1
                                    ! calculation of new concentrations of dissolved variables  in pore water
                                    ! in old water volume => mixed in layer k-1
                                    vola_inv = 1._rsh/vola

                                    ! iv=0 : salinity (temperature is treated elsewhere
                                    iv = 0
                                    cv_sed(iv, k - 1, i, j) = vola_inv*(cv_sed(iv, k - 1, i, j)*volakm1 + &
                                                                        cv_sed(iv, k, i, j)*volak)
                                    !  flu_fusion(iv)=flu_fusion(iv)+cv_sed(iv,k-1,i,j)*dvol
                                    DO iv = nvp + 1, nv_use2
                                       cv_sed(iv, k - 1, i, j) = vola_inv*(cv_sed(iv, k - 1, i, j)*volakm1 + &
                                                                           cv_sed(iv, k, i, j)*volak)
                                       ! flu_fusion(iv)=flu_fusion(iv)+cv_sed(iv,k-1,i,j)*dvol
                                    END DO
                                 END IF

                                 volpwak(k - 1) = volpwak(k - 1) + volpwak(k)

                                 DO kp = k, ksmax - 1
                                    dzs(kp, i, j) = dzs(kp + 1, i, j)
                                    volpwak(kp) = volpwak(kp + 1)
                                    DO iv = 0, nv_use2
                                       cv_sed(iv, kp, i, j) = cv_sed(iv, kp + 1, i, j)
                                    END DO
                                    c_sedtot(kp, i, j) = c_sedtot(kp + 1, i, j)
                                    poro(kp, i, j) = poro(kp + 1, i, j)
                                    crel_mud(kp, i, j) = crel_mud(kp + 1, i, j)
                                    poro_mud(kp, i, j) = poro_mud(kp + 1, i, j)
                                 END DO
                                 dzs(ksmax:ksdmax, i, j) = 0.0_rsh
                                 c_sedtot(ksmax:ksdmax, i, j) = -valmanq
                                 cv_sed(0:nv_use2, ksmax:ksdmax, i, j) = -valmanq
                                 poro(ksmax:ksdmax, i, j) = 0.0_rsh
                                 crel_mud(ksmax:ksdmax, i, j) = 0.0_rsh
                                 poro_mud(ksmax:ksdmax, i, j) = 0.0_rsh
                                 ksmax = ksmax - 1
                              END IF
                              ! end fusion

                           END DO

                           ! updating ksma (ksmax can be modified in the routine)
                           ksmaxa = ksma(i, j)
                           ksma(i, j) = ksmax
                        END IF
                        ! end of l_consolid

          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!!!!!!!!!  PARTICULATE BIOTURBATION     !!!!!!!!!!!!!
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                        ! explicit scheme by fractional step :  bioturbation treated as a diffusion mixing
                        IF (l_bioturb .AND. ksma(i, j) > ksmi(i, j)) THEN

                           ! again estimation of bioturb and biodiff coefs if sed layers number has changed during diter
                           IF (ksmax .NE. ksmax_turb_part) THEN
                              CALL sed_mustang_coefbioturb_part(i, j, difbio)
                              ksmax_turb_part = ksmax
                           END IF
                           cvsednew(:, :) = 0.0_rsh
                           k = ksmax
                           dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)
                           dtsdzsmin = REAL(dtiter, rsh)/MIN(dzs(k, i, j), dzs(k - 1, i, j))
                           IF (dtsdzsmin > 0.5_rsh*dzs(k, i, j)/(difbio(k - 1, imud1) + 1.e-10_rsh) .AND. &
                               difbio(k - 1, imud1) > 1.e-13) THEN
                              ! instant mixing
                              DO iv = isand1, nvp
                                 cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j)*dzs(k, i, j) + &
                                                        cv_sed(iv, k - 1, i, j)*dzs(k - 1, i, j)) &
                                                       /(dzs(k, i, j) + dzs(k - 1, i, j))
                                 cv_sed(iv, k - 1, i, j) = cv_sed(iv, k, i, j)
                                 cvsednew(iv, k) = cv_sed(iv, k, i, j)
                                 cvsednew(iv, k) = cv_sed(iv, k - 1, i, j)
                              END DO
                              IF (l_diss_insed) THEN
                                 cv_sed(-1, k, i, j) = (cv_sed(-1, k, i, j)*dzs(k, i, j) + &
                                                        cv_sed(-1, k - 1, i, j)*dzs(k - 1, i, j)) &
                                                       /(dzs(k, i, j) + dzs(k - 1, i, j))
                                 cv_sed(-1, k - 1, i, j) = cv_sed(-1, k, i, j)
                                 cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j)
                                 cvsednew(nvp + 1, k) = cv_sed(-1, k - 1, i, j)
                              END IF
                           ELSE
                              DO iv = isand1, nvp
                                 cvsednew(iv, k) = cv_sed(iv, k, i, j) + &
                                                   dtsdzs*difbio(k - 1, iv)*dzsiin(k - 1)* &
                                                   (cv_sed(iv, k - 1, i, j) - cv_sed(iv, k, i, j))
                              END DO
                              IF (l_diss_insed) THEN
                                 cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j) + &
                                                        dtsdzs*difbio(k - 1, iv)*dzsiin(k - 1)* &
                                                        (cv_sed(-1, k - 1, i, j) - cv_sed(-1, k, i, j))
                              END IF
                           END IF
                           DO k = ksmax - 1, ksmin + 1, -1
                              dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)
                              dtsdzsmin = REAL(dtiter, rsh)/MIN(dzs(k, i, j), dzs(k - 1, i, j), dzs(k + 1, i, j))
                              IF (dtsdzsmin > 0.5_rsh*dzs(k, i, j)/(difbio(k, imud1) + 1.e-10_rsh) .AND. &
                                  difbio(k, imud1) > 1.e-13) THEN
                                 ! instant mixing
                                 DO iv = isand1, nvp
                                    cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j)*dzs(k, i, j) + &
                                                           cv_sed(iv, k - 1, i, j)*dzs(k - 1, i, j) + &
                                                           cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)) &
                                                          /(dzs(k, i, j) + dzs(k - 1, i, j) + dzs(k + 1, i, j))
                                    cv_sed(iv, k - 1, i, j) = cv_sed(iv, k, i, j)
                                    cv_sed(iv, k + 1, i, j) = cv_sed(iv, k, i, j)
                                    cvsednew(iv, k) = cv_sed(iv, k, i, j)
                                    cvsednew(iv, k - 1) = cv_sed(iv, k - 1, i, j)
                                    cvsednew(iv, k + 1) = cv_sed(iv, k + 1, i, j)
                                 END DO
                                 IF (l_diss_insed) THEN
                                    cv_sed(-1, k, i, j) = (cv_sed(-1, k, i, j)*dzs(k, i, j) + &
                                                           cv_sed(-1, k - 1, i, j)*dzs(k - 1, i, j) + &
                                                           cv_sed(-1, k + 1, i, j)*dzs(k + 1, i, j)) &
                                                          /(dzs(k, i, j) + dzs(k - 1, i, j) + dzs(k + 1, i, j))
                                    cv_sed(-1, k - 1, i, j) = cv_sed(-1, k, i, j)
                                    cv_sed(-1, k + 1, i, j) = cv_sed(-1, k, i, j)
                                    cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j)
                                    cvsednew(nvp + 1, k - 1) = cv_sed(-1, k - 1, i, j)
                                    cvsednew(nvp + 1, k + 1) = cv_sed(-1, k + 1, i, j)
                                 END IF
                              ELSE
                                 DO iv = isand1, nvp
                                    cvsednew(iv, k) = cv_sed(iv, k, i, j) + dtsdzs*( &
                                                      difbio(k, iv)*dzsiin(k)*cv_sed(iv, k + 1, i, j) &
                                                      - (difbio(k, iv)*dzsiin(k) &
                                                         + difbio(k - 1, iv)*dzsiin(k - 1))*cv_sed(iv, k, i, j) &
                                                      + difbio(k - 1, iv)*dzsiin(k - 1)*cv_sed(iv, k - 1, i, j))
                                 END DO
                                 IF (l_diss_insed) THEN
                                    cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j) + dtsdzs*( &
                                                           difbio(k, iv)*dzsiin(k)*cv_sed(-1, k + 1, i, j) &
                                                           - (difbio(k, iv)*dzsiin(k) &
                                                              + difbio(k - 1, iv)*dzsiin(k - 1))*cv_sed(-1, k, i, j) &
                                                           + difbio(k - 1, iv)*dzsiin(k - 1)*cv_sed(-1, k - 1, i, j))
                                 END IF
                              END IF
                           END DO
                           k = ksmin
                           dtsdzs = REAL(dtiter, rsh)/dzs(k, i, j)
                           dtsdzsmin = REAL(dtiter, rsh)/MIN(dzs(k, i, j), dzs(k + 1, i, j))
                           IF (dtsdzsmin > 0.5_rsh*dzs(k, i, j)/(difbio(k, imud1) + 1.e-10_rsh) .AND. &
                               difbio(k, imud1) > 1.e-13) THEN
                              ! instant mixing
                              DO iv = isand1, nvp
                                 cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j)*dzs(k, i, j) + &
                                                        cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)) &
                                                       /(dzs(k, i, j) + dzs(k + 1, i, j))
                                 cv_sed(iv, k + 1, i, j) = cv_sed(iv, k, i, j)
                                 cvsednew(iv, k) = cv_sed(iv, k, i, j)
                                 cvsednew(iv, k + 1) = cv_sed(iv, k + 1, i, j)
                              END DO
                              cv_sed(-1, k, i, j) = (cv_sed(-1, k, i, j)*dzs(k, i, j) + cv_sed(-1, k + 1, i, j)*dzs(k + 1, i, j)) &
                                                    /(dzs(k, i, j) + dzs(k + 1, i, j))
                              cv_sed(-1, k + 1, i, j) = cv_sed(-1, k, i, j)
                              cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j)
                              cvsednew(nvp + 1, k + 1) = cv_sed(-1, k + 1, i, j)
                           ELSE
                              DO iv = isand1, nvp
                                 cvsednew(iv, k) = cv_sed(iv, k, i, j) + &
                                                   dtsdzs*difbio(k, iv)*dzsiin(k)*(cv_sed(iv, k + 1, i, j) - cv_sed(iv, k, i, j))
                              END DO
                              cvsednew(nvp + 1, k) = cv_sed(-1, k, i, j) + &
                                                     dtsdzs*difbio(k, iv)*dzsiin(k)*(cv_sed(-1, k + 1, i, j) - cv_sed(-1, k, i, j))
                           END IF
                           DO k = ksmin, ksmax
                              cv_sed(isand1:nvp, k, i, j) = cvsednew(isand1:nvp, k)
                              cv_sed(-1, k, i, j) = cvsednew(nvp + 1, k)
                           END DO
                           ! computing new concentrations/porosities :
                           DO k = ksmin, ksmax
                              c_sedtot(k, i, j) = 0.0_rsh
                              cvolp = 0.0_rsh
                              DO iv = 1, nvpc
                                 c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)
                                 cvolp = cvolp + cv_sed(iv, k, i, j)/ros(iv)
                              END DO
                              poro(k, i, j) = 1.0_rsh - cvolp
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
                                 poro_mud(k, i, j) = 0.0_rsh
                              ELSE
                                 poro_mud(k, i, j) = 1.0_rsh - crel_mud(k, i, j)/ros(1)
                              END IF
                           END DO
                           ! mixing of particulate leads to dissolved mixing (taking into account further with winter)
                        END IF
                        ! end of l_bioturb

                     ELSE
                        dtiter = dtrest
                     END IF
                     ! several possible steps of consolidation or bioturbation
                     dtrest = dtrest - dtiter
                     l_continue_substep = (dtrest .GE. 1.0_rlg)
                  END DO

                  IF (l_diss_insed .AND. l_fluxwat_IWS) THEN
                     IF ((l_consolid .OR. l_bioturb)) THEN

                        ! Exchange flux at the water/sediment interface
                        ! and intertitial water vertical rates
                        ! ---------------------------------------------
                        !  fluconsol is flux resulting from consolidation, >0 upwards, centered at the upper interface
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!! interstitial water vertical rates  : winter (m3/m2/s) k :between k and k+1
          !!!! total flux of dissolved substance due to fusion (melting) : M/m2/s
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                        winter(ksmin - 1) = 0.0_rsh
                        volpwnv_tot = 0.0_rsh
                        DO k = ksmin, ksmax
                           volpwk = poro(k, i, j)*dzs(k, i, j)
                           volpwnv_tot = volpwnv_tot + volpwk
                           winter(k) = winter(k - 1) + (volpwak(k) - volpwk)*dt_sed_inv
                        END DO

          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!! water fluxes between water and sediment due to consolidation and fusion (m3/s)
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                        IF (l_fluxwat_IWS) phieau_s2w_consol(i, j) = (volpwa_tot - volpwnv_tot)*surf_cell(i, j)
                        !  flu_dyninsed is the flux due to consolidation at the interface, >0 upwards (M/m2)
                        flu_dyninsed(0, i, j) = winter(ksmax)*cv_sed(0, ksmax, i, j)*REAL(dt_sed_eff, rsh)
                        flu_dyninsed(nvp + 1:nv_use2, i, j) = &
                           winter(ksmax)*cv_sed(nvp + 1:nv_use2, ksmax, i, j)*REAL(dt_sed_eff, rsh)

          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!!!!!  END consolidation -  bioturbation                 !!!
          !!!!!!!    update thicknesses and intermediate porosities  !!!
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                        poroin(ksma(i, j)) = poro(ksma(i, j), i, j)
                        DO k = ksmi(i, j), ksma(i, j) - 1
                           dzsiin(k) = 2.0_rsh/(dzs(k, i, j) + dzs(k + 1, i, j))
                           poroin(k) = 0.5_rsh*(poro(k + 1, i, j) + poro(k, i, j))
                        END DO
                     END IF  ! end test l_consolid or l_bioturb
                  END IF

                  IF (l_diss_insed) THEN

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!!!!!!!!  DIFFUSION -BIOTURBATION DES VARIABLES DISSOUTES       !!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                     IF (l_biodiffs .AND. ksmax .NE. ksmax_turb_diss) THEN
                        ! calculation of biodiffusion coef to be updated if the number of layers has changed during diter
                        CALL sed_mustang_coefbioturb_diss(i, j, difbio)
                        ksmax_turb_diss = ksmax
                     END IF

                     hcrit = MAX(0.0_rsh, htot(i, j) - h0fond)
                     disvi(:, :) = 0.0_rsh
                     conc_bottom(:) = 0.0_rsh

                     ! calculation of diffusion / biodiffusion rates in the sediment
              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                     IF (l_diffused .OR. l_biodiffs) THEN

                        DO ivv = 0, nv_use2 - nvp
                           iv = ivdiss(ivv)

                           k = ksmax
                           IF (choice_flxdiss_diffsed == 1) THEN
                              disvi(k, ivv) = 2.0_rsh*xdifsi1/(dzs(k, i, j) + epn_bottom_mustang(i, j))
                           ELSE IF (choice_flxdiss_diffsed == 2) THEN
                              disvi(k, ivv) = xdifsi1/(dzs(k, i, j)*0.5_rsh + epdifi)
                           ELSE
                              ! in the boundary layer : Boudreau formulation  (1997)
                              ! diffusion rate= D/deltae=beta (page 182) eq 5.55 a 5.56)
                              ! and beta =0.0889 u* Sc^(-0.704)
                              ! formula of Shaw and Hanratty (1977) eq 5.58 in Boudreau
                              ! Sc  Schmidt number = kinematic viscosity / mass diffusivity
                              ! of the order of 1000 but may vary with the substance  !!!!!!! TO REVIEW!!!!!!!!!

                              ! disvi(k,ivv)=0.0889*ustarbot(i,j)*(1000._rsh)**(-0.704)
                              IF (iv < 1) THEN     ! Sc kept = 1000 for  Temp and Sal
                                 Sc = 1000.0_rsh
                              ELSE              ! Modif Martin, Schmidt number for all subs excepted T and S : Sc= nu/D (Sideman & Pinczewski,1975)
                                 p = 0.0_rsh     ! No impact of pressure (for now)
                                 ! mu = dynamic viscosity in centipoise 10-2 g/cm/s (Kulkula et al. 1987, in Boudreau p.94)
                                 mu = 0.01*(1.791_rsh - 6.144e-02_rsh*temp_bottom_mustang(i, j) &
                                            + 1.451e-03_rsh*temp_bottom_mustang(i, j)**2 &
                                            - 1.6826e-05_rsh*temp_bottom_mustang(i, j)**3 - 1.529e-04_rsh*p + 8.3885e-08_rsh*p*p &
                                            + 2.4727e-03_rsh*sal_bottom_mustang(i, j) &
                                            + temp_bottom_mustang(i, j)*(6.0574e-06_rsh*p - 2.676e-09_rsh*p*p) &
                                            + sal_bottom_mustang(i, j)*(4.8429e-05_rsh*temp_bottom_mustang(i, j) &
                                                                        - 4.7172e-06_rsh*temp_bottom_mustang(i, j)**2 &
                                                                        + 7.5986e-08_rsh*temp_bottom_mustang(i, j)**3))
                                 nu = mu*rowinv*100                               ! 1/roro or rowinv in cm3/g and nu = cinematic viscosity in cm2/s
                                 IF (D0_funcT_opt(iv) == 1) THEN
                                    D0 = (D0_m0(iv) + D0_m1(iv)*temp_bottom_mustang(i, j))*1e-06_rsh     ! D0 in cm2/s
                                 ELSEIF (D0_funcT_opt(iv) == 2) THEN
                                    D0 = (D0_m0(iv) + D0_m1(iv)*(temp_bottom_MUSTANG(i, j) + 273.15_rsh)/mu)*1e-05_rsh
                                 ELSE
                                    D0 = 0.0_rsh
                                 END IF
                                 IF (D0 > 0.0_rsh) THEN
                                    Sc = nu/D0
                                 ELSE
                                    Sc = HUGE(Sc)       ! D0=0: no molecular diffusion
                                 END IF
                              END IF
                              disvi(k, ivv) = 0.0889*ustarbot(i, j)*Sc**(-0.704)
                              !write(*,*)'Beta mass transfert coef at the interface =',disvi(k)
                           END IF
                           disvi(k, ivv) = disvi(k, ivv)*hcrit/(hcrit + epsilon_mustang)
                           DO k = ksmax - 1, ksmin, -1
                              IF (iv < 1) THEN     ! xdifd1 unchanged for Temp and Sal for now (defined in paramustang)
                                 ! formulation according to the tortuosity Dsed=Dpure/Tortuosite^2
                                 ! tortuosity function of porosity (eq 4.120)
                                 ! in Boudreau 1997 p 132 ! tortuosity^2=1-log(poro^2)
                                 !disvi(k,ivv)=xdifs1*dzsiin(k,i,j)/(1-LOG(poro(k,i,j)**2))
                                 disvi(k, ivv) = (xdifs1/(1.0_rsh - 2.0_rsh*LOG(poro(k, i, j))) + difbio(k, iv))*dzsiin(k)
                              ELSE              ! Modif Martin, diffusion for all substances excepted T,S
                                 IF (D0_funcT_opt(iv) == 1) THEN
                                    D0 = (D0_m0(iv) + D0_m1(iv)*cv_sed(-1, k, i, j))*1e-06_rsh     ! D0 in cm2/s
                                 ELSEIF (D0_funcT_opt(iv) == 2) THEN
                                    p = 0.0_rsh     ! No impact of the pressure (for now)
                                    ! mu = dynamic viscosivity in centipoise 10-2 g/cm/s (Kulkula et al. 1987, in Boudreau p.94)
                                    mu = 0.01*(1.791_rsh - 6.144e-02_rsh*cv_sed(-1, k, i, j) &
                                               + 1.451e-03_rsh*cv_sed(-1, k, i, j)**2 &
                                               - 1.6826e-05_rsh*cv_sed(-1, k, i, j)**3 - 1.529e-04_rsh*p + 8.3885e-08_rsh*p*p &
                                               + 2.4727e-03_rsh*cv_sed(0, k, i, j) &
                                               + cv_sed(-1, k, i, j)*(6.0574e-06_rsh*p - 2.676e-09_rsh*p*p) &
                                               + cv_sed(0, k, i, j)*(4.8429e-05_rsh*cv_sed(-1, k, i, j) &
                                                                     - 4.7172e-06_rsh*cv_sed(-1, k, i, j)**2 &
                                                                     + 7.5986e-08_rsh*cv_sed(-1, k, i, j)**3))
                                    D0 = (D0_m0(iv) + D0_m1(iv)*(cv_sed(-1, k, i, j) + 273.15_rsh)/mu)*1e-05_rsh
                                 ELSE
                                    D0 = 0.0_rsh
                                 END IF
                                 xdifs1b = D0*0.94_rsh  ! convertion from 'infinite-dilution' into 'porewater' diff (Li&Gregory, 1974 in Boudreau p.125)
                                 xdifs1b = xdifs1b/10000.0_rsh      ! from cm2/s to m2/s
                                 disvi(k, ivv) = (xdifs1b/(1.0_rsh - 2.0_rsh*LOG(poro(k, i, j))) + difbio(k, iv))*dzsiin(k)
                              END IF
                           END DO
                        END DO

                        conc_bottom(0) = sal_bottom_mustang(i, j)
                        DO ivv = 1, nv_use2 - nvp
                           iv = ivv + nvp
                           conc_bottom(ivv) = cw_bottom_mustang(iv, i, j)
                        END DO

                     END IF  !(diffused)

                     !resolution of the advection / diffusion equation (advection by consolidation)
                     IF (ksmax > ksmin) THEN
!
                        !where there are several layers:
                        !--------------------------------
                        !coefficients of the matrix
                        DO ivv = 0, nv_use2 - nvp
                           iv = ivdiss(ivv)
                           k = ksmin
                           dzssdt = dzs(k, i, j)*dt_sed_inv
                           aa(k) = 0.0_rsh
                           bb(k) = poro(k, i, j)*dzssdt + disvi(k, ivv)*poroin(k) + winter(k)*fexcs
                           cc(k) = -disvi(k, ivv)*poroin(k) + winter(k)*cexcs
                           dd(k) = cv_sed(iv, k, i, j)*volpwak(k)*dt_sed_inv
                           DO k = ksmin + 1, ksmax - 1
                              dzssdt = dzs(k, i, j)*dt_sed_inv
                              aa(k) = -disvi(k - 1, ivv)*poroin(k - 1) - winter(k - 1)*fexcs
                              bb(k) = poro(k, i, j)*dzssdt + disvi(k - 1, ivv)*poroin(k - 1) + disvi(k, ivv)*poroin(k) &
                                      + winter(k)*fexcs - winter(k - 1)*cexcs
                              cc(k) = -disvi(k, ivv)*poroin(k) + winter(k)*cexcs
                              dd(k) = cv_sed(iv, k, i, j)*volpwak(k)*dt_sed_inv
                           END DO
                           k = ksmax
                           aa(k) = -disvi(k - 1, ivv)*poroin(k - 1) - winter(k - 1)*fexcs
                           bb(k) = dzs(k, i, j)*poro(k, i, j)*dt_sed_inv + disvi(k - 1, ivv)*poroin(k - 1) &
                                   + disvi(k, ivv) + winter(k) - winter(k - 1)*cexcs
                           cc(k) = 0.0_rsh
                           fludif(iv, i, j) = disvi(k, ivv)*conc_bottom(ivv)
                           dd(k) = cv_sed(iv, k, i, j)*volpwak(k)*dt_sed_inv + fludif(iv, i, j)
!
                           ! resolution of the tridiagonal system
                           dd(1) = dd(1)/bb(1)
                           DO k = ksmin + 1, ksmax
                              bb(k) = bb(k) - aa(k)*cc(k - 1)/bb(k - 1)
                              dd(k) = (dd(k) - aa(k)*dd(k - 1))/bb(k)
                           END DO
                           cv_sed(iv, ksmax, i, j) = dd(ksmax)
                           DO k = ksmax - 1, ksmin, -1
                              cv_sed(iv, k, i, j) = dd(k) - cc(k)*cv_sed(iv, k + 1, i, j)/bb(k)
                           END DO
                        END DO

                     ELSE
                        !where there is only one layer (ksmax=ksmin):
                        !--------------------------------------------
                        DO ivv = 0, nv_use2 - nvp
                           iv = ivdiss(ivv)
                           k = ksmax
                           fludif(iv, i, j) = disvi(k, ivv)*conc_bottom(ivv)
                           cv_sed(iv, k, i, j) = &
                              (cv_sed(iv, k, i, j)*volpwak(k) + fludif(iv, i, j)*REAL(dt_sed_eff, rsh)) &
                              /(dzs(k, i, j)*poro(k, i, j) + (disvi(k, ivv) + winter(k))*REAL(dt_sed_eff, rsh))
                        END DO
                     END IF
!
                     !  exchange flux at the water / sediment interface:
                     !  ------------------------------------------
                     !  fludif is the diffusion flux at the interface, >0 down  ==> M/m2
                     IF (l_diffused .OR. l_biodiffs) THEN
                        DO ivv = 0, nv_use2 - nvp
                           iv = ivdiss(ivv)
                           fludif(iv, i, j) = &
                              (fludif(iv, i, j) - disvi(ksmax, ivv)*cv_sed(iv, ksmax, i, j))*REAL(dt_sed_eff, rsh)
                        END DO                         ! end loop on  iv

                     END IF                     ! test on iv ( var dissoutes seules)

                  END IF
               END IF    ! test if existence sediment

       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       !!!!!!!!!!!!   END OF DYNAMIC PROCESS IN SEDIMENT                !!
       !!!!!!!!!!!!  CALCULATION OF WATER  FLUX                         !!
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               ! si la cellule est mise a sec  ==> on cumule les apports d  eau et les flux de
               !  substances dissoutes pour ne pas perdre de la matiere
               ! if the cell is dry ==> one cumulates the contributions of water and the flows of
               ! dissolved substances so as not to lose matter
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

               IF (htot(i, j) .LE. h0fond) THEN
                  ! no water
                  IF (l_fluxwat_IWS) THEN
                     ! phieau_s2w_drycell in m3
                     phieau_s2w_drycell(i, j) = phieau_s2w_drycell(i, j) + REAL(phieau_s2w_consol(i, j), rlg)
                  END IF
                  IF (l_diss_insed) THEN
                     !fluconsol_drycell : cumul => M/m2
                     fluconsol_drycell(0, i, j) = fluconsol_drycell(0, i, j) + flu_dyninsed(0, i, j)
                     fluconsol_drycell(nvp + 1:nv_use2, i, j) = fluconsol_drycell(nvp + 1:nv_use2, i, j) &
                                                                + flu_dyninsed(nvp + 1:nv_use2, i, j)
                     fluconsol(0, i, j) = 0.0_rsh
                     fluconsol(nvp + 1:nv_use2, i, j) = 0.0_rsh
                  END IF
               ELSE
                  IF (l_fluxwat_IWS) THEN
                     ! phieau_s2w in m3
                     phieau_s2w(i, j) = phieau_s2w(i, j) + phieau_s2w_drycell(i, j) + &
                                        REAL(phieau_s2w_consol(i, j), rlg)
                     phieau_s2w_drycell(i, j) = 0.0_rlg
                  END IF
                  IF (l_diss_insed) THEN
                     ! fluconsol  => M/m2 will be distributed in flx_s2w (M/m2/s)
                     fluconsol(0, i, j) = flu_dyninsed(0, i, j) + fluconsol_drycell(0, i, j)
                     fluconsol(nvp + 1:nv_use2, i, j) = flu_dyninsed(nvp + 1:nv_use2, i, j) &
                                                        + fluconsol_drycell(nvp + 1:nv_use2, i, j)
                     fluconsol_drycell(0, i, j) = 0.0_rsh
                     fluconsol_drycell(nvp + 1:nv_use2, i, j) = 0.0_rsh
                  END IF
               END IF

            END DO
         END DO

         t_dyninsed = time + dt_sed_cor

      ELSE

         fluconsol(:, :, :) = 0.0_rsh
         fludif(0:nv_adv, :, :) = 0.0_rsh

      END IF

   END SUBROUTINE sed_mustang_consol_diff_bioturb

!!==============================================================================
   SUBROUTINE sed_mustang_split_surflayer(i, j, ksmax)
!
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_split_surflayer  ***
      !&E
      !&E ** Purpose : splitting surface layer if too thick
      !&E
      !&E ** Description : can be used when one wants to always keep thin layers
      !&E                  on the surface of the sediment, for biology for example.
      !&E                  nlayer_surf_sed : numbre of thin layers at sediment surface
      !&E                  dzsmax : max thickness at surface sediment (dzsmax_bottom below)
      !&E
      !&E ** Called by :  mustang_update
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)            :: i, j
      INTEGER, INTENT(INOUT)         :: ksmax

  !! * Local declarations
      INTEGER                          :: k, kk, ks_surf, nlayer, nn, ks_split_min, iv, nk
      INTEGER                          :: nlayer_a_fusion, nlayer_splitt
      INTEGER, DIMENSION(ksdmax)       :: nlayer_splitk
      REAL(KIND=rsh)                   :: dzsa, poroa, cvolp, zz
      REAL(KIND=rsh)                   :: dzspwi

   !! * executable statement
   !!   --------------------
      ! splitting : evaluating number of layers to be splitting (ks_split_min to ks_surf)
      !                    and number of new layers in each layer to be splitting (nayler_split(k))
      !                    and number of new layers at the end of splitting (nayler)
      ks_surf = ksmax
      IF (ks_surf > ksmi(i, j)) THEN
         zz = 0.0_rsh
         k = ks_surf
         nlayer_splitk(:) = 0
         nlayer_splitt = 0
         DO WHILE (zz < (nlayer_surf_sed*dzsmax(i, j) - dzsmin) &
                   .AND. ks_surf - k < nlayer_surf_sed .AND. k > ksmi(i, j))
            zz = zz + dzs(k, i, j)
            !  nombre de couches a prevoir  (number of layers to predict)
            nlayer_splitt = nlayer_splitt + INT(dzs(k, i, j)/(dzsmax(i, j) + 5.0_rsh*dzsmin))
            k = k - 1
         END DO
         IF (nlayer_splitt > 0) THEN
            !split yes
            ks_split_min = MAX(2, k)
            ! number of layers limited by the max depth chosen for the well-discrete surface layer
            nlayer_splitt = nlayer_splitt - INT((zz - nlayer_surf_sed*dzsmax(i, j))/(dzsmax(i, j) + 5.0_rsh*dzsmin)) + 1
            IF (nlayer_splitt > ksdmax - ks_surf) THEN
               !  melting at the bottom because not enough layers for split
               nlayer_a_fusion = nlayer_splitt - (ksdmax - ks_surf)
               DO k = 1, nlayer_a_fusion
                  CALL mustang_merge_bottomlayers(i, j, ks_surf)
               END DO
               ! everything is shifted: ks_surf and ks_split_min go down if merge at the bottom
               ks_split_min = ks_split_min - nlayer_a_fusion
            END IF

            ! splitting surface layer first above ks_surf
            k = ks_surf
            ! first layer at surface , split only if dzs>dzsmax+10 dzsmin
            ! number of layers to split (not counting the ks_surf layer itself)
            nlayer_splitk(k) = MIN(nlayer_surf_sed, INT(dzs(ks_surf, i, j)/(dzsmax(i, j) + 5._rsh*dzsmin)))
            ! split of layers ks_surf+1 to ks_surf+nlayer_split
            DO kk = k + 1, k + nlayer_splitk(k)
               dzs(kk, i, j) = dzsmax(i, j)
               cv_sed(:, kk, i, j) = cv_sed(:, k, i, j)
               c_sedtot(kk, i, j) = c_sedtot(k, i, j)
               poro(kk, i, j) = poro(k, i, j)
            END DO
            ! calculating the residual thickness of the previously surface layer
            dzs(ks_surf, i, j) = dzs(ks_surf, i, j) - nlayer_splitk(k)*dzsmax(i, j)

            ! number of added layers
            nlayer_splitt = nlayer_splitk(k)
            ! new ksmax
            ksmax = ks_surf + nlayer_splitk(k)
            ! loop on the extra layers below that are to split
            DO k = ks_surf - 1, ks_split_min, -1

               ! if the layer above has not been splited because too thin, we go
               IF (nlayer_splitk(k + 1) > 0) THEN
                  ! we test the thickness of the layer above to merge it if it is too thin
                  IF (dzs(k + 1, i, j) < dzsmin) THEN
                     ! fusion of above layer (k+1) which was splitting before and layer to be split (k)
                     ! dzs/poro here always use the simple volume-sum +
                     ! composition-derived formula, with no closure-law call
                     ! at all, regardless of poro_option - confirmed against
                     ! master's compiled sed_MUSTANG_split_surflayer
                     ! (key_MUSTANG_V2 active), which never calls
                     ! MUSTANGV2_comp_poro_mixsed in either of its two fusion
                     ! blocks
                     dzsa = dzs(k, i, j)
                     poroa = poro(k, i, j)
                     dzs(k, i, j) = dzs(k, i, j) + dzs(k + 1, i, j)
                     cvolp = 0.0_rsh
                     c_sedtot(k, i, j) = 0.0_rsh
                     DO iv = 1, nvp
                        cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j)*dzsa + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j))/dzs(k, i, j)
                        c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)*typart(iv)
                        cvolp = cvolp + cv_sed(iv, k, i, j)*typart(iv)/ros(iv)
                     END DO
                     poro(k, i, j) = 1.0_rsh - cvolp

                     IF (l_diss_insed) THEN
                        ! dissolved variable in pore waters and water fluxes at the interface
                        ! --------------------------------------------------------------------
                        ! deliberately not using mustang_eval_dissvar_IWSflux here (unlike
                        ! other fusion sites) - not worth the call for this little computation;
                        ! same simple inline weighted average used for V1 and V2 alike
                        dzspwi = 1.0_rsh/(dzs(k, i, j)*poro(k, i, j))
                        DO iv = -1, 0
                           cv_sed(iv, k, i, j) = dzspwi*(cv_sed(iv, k, i, j)*dzsa*poroa &
                                                         + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)*poro(k + 1, i, j))
                        END DO
                        DO iv = nvp + 1, nv_adv
                           cv_sed(iv, k, i, j) = dzspwi*(cv_sed(iv, k, i, j)*dzsa*poroa &
                                                         + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)*poro(k + 1, i, j))
                        END DO
                     END IF

                     DO kk = k + 1, ksmax - 1
                        dzs(kk, i, j) = dzs(kk + 1, i, j)
                        poro(kk, i, j) = poro(kk + 1, i, j)
                        c_sedtot(kk, i, j) = c_sedtot(kk + 1, i, j)
                        DO iv = -1, nv_adv
                           cv_sed(iv, kk, i, j) = cv_sed(iv, kk + 1, i, j)
                        END DO
                        crel_mud(kk, i, j) = crel_mud(kk + 1, i, j)
                        poro_mud(kk, i, j) = poro_mud(kk + 1, i, j)
                     END DO
                     ksmax = ksmax - 1
                     ! the layer vacated by the shift above (old ksmax,
                     ! now beyond the decremented ksmax) must be cleared,
                     ! otherwise c_sedtot/cv_sed stay stale there
                     dzs(ksmax + 1, i, j) = 0.0_rsh
                     poro(ksmax + 1, i, j) = 0.0_rsh
                     cv_sed(:, ksmax + 1, i, j) = 0.0_rsh
                     c_sedtot(ksmax + 1, i, j) = 0.0_rsh
                     nlayer_splitk(k + 1) = nlayer_splitk(k + 1) - 1
                  END IF
               END IF
               ! number of  layers to split in layer k, limited if the number of layers nlayer_surf_sed is reached
               nlayer_splitk(k) = MIN(nlayer_surf_sed - (ksmax - k - 1), INT(dzs(k, i, j)/(dzsmax(i, j) + 5.0_rsh*dzsmin)))
               nlayer_splitk(k) = MAX(0, nlayer_splitk(k))
               IF (nlayer_splitk(k) > 0) THEN
                  ! moving all surface layers above for addition new splitting layers issued from k layer
                  ! toutes les couches au dessus de la couche k sont decalees vers le haut pour faire la place
                  ! aux nouvelles couches
                  dzs(k + nlayer_splitk(k) + 1:ksmax + nlayer_splitk(k), i, j) = dzs(k + 1:ksmax, i, j)
                  cv_sed(:, k + nlayer_splitk(k) + 1:ksmax + nlayer_splitk(k), i, j) = cv_sed(:, k + 1:ksmax, i, j)
                  c_sedtot(k + nlayer_splitk(k) + 1:ksmax + nlayer_splitk(k), i, j) = c_sedtot(k + 1:ksmax, i, j)
                  poro(k + nlayer_splitk(k) + 1:ksmax + nlayer_splitk(k), i, j) = poro(k + 1:ksmax, i, j)
                  nlayer_splitt = nlayer_splitt + nlayer_splitk(k)

                  ! splitting layer k
                  DO kk = k + 1, k + nlayer_splitk(k)
                     dzs(kk, i, j) = dzsmax(i, j)
                     cv_sed(:, kk, i, j) = cv_sed(:, k, i, j)
                     c_sedtot(kk, i, j) = c_sedtot(k, i, j)
                     poro(kk, i, j) = poro(k, i, j)
                     crel_mud(kk, i, j) = crel_mud(k, i, j)
                     poro_mud(kk, i, j) = poro_mud(k, i, j)
                  END DO
                  ksmax = ksmax + nlayer_splitk(k)

                  ! rest of k layer thickness
                  dzs(k, i, j) = dzs(k, i, j) - nlayer_splitk(k)*dzsmax(i, j)
               END IF

            END DO
            ks_split_min = ksmax - nlayer_surf_sed

            ! fusion of the last split layer with the layer underneath (elimination of the remainder of the last split layer)
            IF (dzs(ks_split_min, i, j) < dzsmax(i, j)*0.5_rsh .AND. ks_split_min > ksmi(i, j)) THEN
               k = ks_split_min - 1
               ! dzs/poro here always use the simple volume-sum +
               ! composition-derived formula, with no closure-law call at
               ! all, regardless of poro_option - confirmed against master's
               ! compiled sed_MUSTANG_split_surflayer (key_MUSTANG_V2
               ! active), which never calls MUSTANGV2_comp_poro_mixsed in
               ! either of its two fusion blocks
               dzsa = dzs(k, i, j)
               poroa = poro(k, i, j)
               dzs(k, i, j) = dzs(k, i, j) + dzs(k + 1, i, j)
               cvolp = 0.0_rsh
               c_sedtot(k, i, j) = 0.0_rsh
               DO iv = 1, nvp
                  cv_sed(iv, k, i, j) = (cv_sed(iv, k, i, j)*dzsa + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j))/dzs(k, i, j)
                  c_sedtot(k, i, j) = c_sedtot(k, i, j) + cv_sed(iv, k, i, j)*typart(iv)
                  cvolp = cvolp + cv_sed(iv, k, i, j)*typart(iv)/ros(iv)
               END DO
               poro(k, i, j) = 1.0_rsh - cvolp

               !!  ici on fait pareil en V2, pas d appel a routine mustang_eval_dissvar_IWSflux
               IF (l_diss_insed) THEN
                  dzspwi = 1.0_rsh/(dzs(k, i, j)*poro(k, i, j))
                  DO iv = -1, 0
                     cv_sed(iv, k, i, j) = dzspwi*(cv_sed(iv, k, i, j)*dzsa*poroa &
                                                   + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)*poro(k + 1, i, j))
                  END DO
                  DO iv = nvp + 1, nv_adv
                     cv_sed(iv, k, i, j) = dzspwi*(cv_sed(iv, k, i, j)*dzsa*poroa &
                                                   + cv_sed(iv, k + 1, i, j)*dzs(k + 1, i, j)*poro(k + 1, i, j))
                  END DO
               END IF
               ! if fusion, elimination of the ks_split_min layer and moving the others
               dzs(ks_split_min:ksmax - 1, i, j) = dzs(ks_split_min + 1:ksmax, i, j)
               cv_sed(:, ks_split_min:ksmax - 1, i, j) = cv_sed(:, ks_split_min + 1:ksmax, i, j)
               c_sedtot(ks_split_min:ksmax - 1, i, j) = c_sedtot(ks_split_min + 1:ksmax, i, j)
               poro(ks_split_min:ksmax - 1, i, j) = poro(ks_split_min + 1:ksmax, i, j)
               ksmax = ksmax - 1
               dzs(ksmax + 1:ksdmax, i, j) = 0.0_rsh
               cv_sed(:, ksmax + 1:ksdmax, i, j) = -valmanq
               c_sedtot(ksmax + 1:ksdmax, i, j) = -valmanq
               poro(ksmax + 1:ksdmax, i, j) = 0.0_rsh
               crel_mud(ksmax + 1:ksdmax, i, j) = 0.0_rsh
               poro_mud(ksmax + 1:ksdmax, i, j) = 0.0_rsh

            END IF

            ! decoupage de la  couche dessous si trop epaisse
            IF (dzs(ks_split_min, i, j) > dzsmax(i, j) + dzsmax(i, j)*0.1_rsh) THEN
               DO k = ksmax + 1, ks_split_min + 2, -1
                  dzs(k, i, j) = dzs(k - 1, i, j)
                  cv_sed(:, k, i, j) = cv_sed(:, k - 1, i, j)
                  c_sedtot(k, i, j) = c_sedtot(k - 1, i, j)
                  poro(k, i, j) = poro(k - 1, i, j)
               END DO
               ksmax = ksmax + 1
               dzs(ks_split_min + 1, i, j) = dzs(ks_split_min, i, j)*0.5_rsh
               cv_sed(:, ks_split_min + 1, i, j) = cv_sed(:, ks_split_min, i, j)
               c_sedtot(ks_split_min + 1, i, j) = c_sedtot(ks_split_min, i, j)
               poro(ks_split_min + 1, i, j) = poro(ks_split_min, i, j)
               dzs(ks_split_min, i, j) = dzs(ks_split_min, i, j)*0.5_rsh
               crel_mud(ks_split_min + 1, i, j) = crel_mud(ks_split_min, i, j)
               poro_mud(ks_split_min + 1, i, j) = poro_mud(ks_split_min, i, j)
            END IF

            ksma(i, j) = ksmax
         END IF   ! if nlayer_splitt > 0
      END IF   ! if ks_surf > 0

   END SUBROUTINE sed_mustang_split_surflayer
!!===========================================================================================
!
   SUBROUTINE sed_mustang_coefbioturb_part(i, j, difbio)
!  !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_coefbioturb_part  ***
      !&E
      !&E ** Purpose :     Bioturbation coefficient in sediment (particulate )
      !&E
      !&E ** Description : 1DV
      !&E  arguments IN : i,j
      !&E  arguments OUT: difbio bioturbation coefficient (treated as a diffusion coefficient)
      !&E
      !&E ** Called by :  sed_mustang_consol_diff_bioturb
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)            :: i, j
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax, -1:nv_adv), INTENT(OUT)  ::difbio

   !! * Local declarations
      INTEGER        :: iv, k, ksmib, ksmin, ksmax
      REAL(KIND=rsh) :: dsurf, somcgravsand, somcmud, coefdifbio, frmud, hsedloc
      LOGICAL        :: l_foundksmib
   !!---------------------------------------------------------------------------
   !! * Executable part

      ksmax = ksma(i, j)
      ksmin = ksmi(i, j)
      difbio(ksdmin:ksdmax, 1:nvp) = 0.0_rsh
      IF (ksmax .GE. ksmin) THEN
         hsedloc = 0.0_rsh
         DO k = ksmin, ksmax
            hsedloc = hsedloc + dzs(k, i, j)
            difbio(k, 1:nvp) = 0.0_rsh
         END DO
         IF (hsedloc < dbiotu0_part) THEN
            ksmib = ksmax
         ELSE
            dsurf = -dzs(ksmax, i, j) ! evaluation of Db (k) at the upper limit
            l_foundksmib = .FALSE.
            DO k = ksmax, ksmin, -1
               dsurf = dsurf + dzs(k, i, j)
               IF (dsurf .GE. dbiotu0_part) THEN
                  ksmib = k
                  l_foundksmib = .TRUE.
                  EXIT
               END IF
               coefdifbio = 1.0_rsh
               IF (dsurf .GE. dbiotum_part) THEN
                  coefdifbio = coefdifbio*EXP(-xbioturbk_part*(dsurf - dbiotum_part)/(dbiotu0_part - dbiotum_part))
               END IF
               difbio(k, isand1:nvp) = coefdifbio*xbioturbmax_part
               IF (l_diss_insed) THEN
                  difbio(k, -1) = coefdifbio*xbioturbmax_part
               END IF
            END DO
            IF (.NOT. l_foundksmib) ksmib = 1
         END IF
         DO k = ksmin, ksmib
            difbio(k, 1:nvp) = 0.0_rsh
            IF (l_diss_insed) THEN
               difbio(k, -1) = 0.0_rsh
            END IF

         END DO
      END IF

   END SUBROUTINE sed_mustang_coefbioturb_part
!!===========================================================================================
!
   SUBROUTINE sed_mustang_coefbioturb_diss(i, j, difbio)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_coefbioturb_diss  ***
      !&E
      !&E ** Purpose :     Bioturbation coefficient in sediment dissolved
      !&E
      !&E ** Description : 1DV
      !&E  arguments IN : i,j
      !&E  arguments OUT: difbio bioturbation coefficient (treated as a diffusion coefficient)
      !&E
      !&E ** Called by :  sed_mustang_consol_diff_bioturb
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)            :: i, j
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax, -1:nv_adv), INTENT(OUT)  ::difbio

   !! * Local declarations
      INTEGER        :: iv, k, ksmib, ksmin, ksmax
      REAL(KIND=rsh) :: dsurf, somcgravsand, somcmud, coefdifbio, frmud, hsedloc
      LOGICAL        :: l_foundksmib
   !!---------------------------------------------------------------------------
   !! * Executable part

      ksmax = ksma(i, j)
      ksmin = ksmi(i, j)
      difbio(ksdmin:ksdmax, nvp + 1:nv_adv) = 0.0_rsh
      difbio(ksdmin:ksdmax, 0) = 0.0_rsh

      IF (ksmax .GE. ksmin) THEN
         hsedloc = 0.0_rsh
         DO k = ksmin, ksmax
            hsedloc = hsedloc + dzs(k, i, j)
            difbio(k, nvp + 1:nv_adv) = 0.0_rsh
         END DO
         IF (hsedloc < dbiotu0_diss) THEN
            ksmib = ksmax
         ELSE
            dsurf = -dzs(ksmax, i, j) ! evaluation of Db (k) at the upper limit
            l_foundksmib = .FALSE.
            DO k = ksmax, ksmin, -1
               dsurf = dsurf + dzs(k, i, j)
               IF (dsurf .GE. dbiotu0_diss) THEN
                  ksmib = k
                  l_foundksmib = .TRUE.
                  EXIT
               END IF
               !difbio dependent on mud fraction ??
               somcgravsand = 0.0_rsh
               DO iv = igrav1, isand2
                  somcgravsand = somcgravsand + cv_sed(iv, k, i, j)
               END DO
               somcmud = 0.0_rsh
               DO iv = imud1, imud2
                  somcmud = somcmud + cv_sed(iv, k, i, j)
               END DO
               frmud = somcmud/(somcgravsand + somcmud)
               IF (frmud < frmud_db_min) THEN
                  coefdifbio = 0.0_rsh
               ELSE IF (frmud > frmud_db_max) THEN
                  coefdifbio = 1.0_rsh
               ELSE
                  coefdifbio = (frmud - frmud_db_min)/(frmud_db_max - frmud_db_min)
               END IF
               IF (dsurf .GE. dbiotum_diss) THEN
                  ! difbio=0 for gravels

                  coefdifbio = coefdifbio*EXP(-xbioturbk_diss*(dsurf - dbiotum_diss)/(dbiotu0_diss - dbiotum_diss))
               END IF
               ! difbio same for sand, muds and dissolved variables here - to be changed by user
               difbio(k, nvp + 1:nv_adv) = coefdifbio*xbioturbmax_diss
               difbio(k, 0) = coefdifbio*xbioturbmax_diss
            END DO
            IF (.NOT. l_foundksmib) ksmib = 1
         END IF
         DO k = ksmin, ksmib
            difbio(k, :) = 0.0_rsh
            difbio(k, 0) = 0.0_rsh
         END DO
      END IF

   END SUBROUTINE sed_mustang_coefbioturb_diss
!!==============================================================================
   SUBROUTINE sed_mustang_constitutivrel(i, j, stateconsol, permeab, sigmapsg)
!
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE sed_mustang_constitutivrel  ***
      !&E
      !&E ** Purpose : applies constitutive relationships for permeability,
      !&E              effective stess
      !&E
      !&E ** Description :
      !&E
      !&E ** Note : g must be known
      !&E
      !&E ** Called by :  sed_mustang_consol_diff_bioturb
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN) :: i, j
      REAL(KIND=rsh), DIMENSION(ksdmin:ksdmax), INTENT(out) :: stateconsol, permeab, sigmapsg

  !! * Local declarations
      INTEGER                        :: k, iv, icond
      REAL(KIND=rsh), DIMENSION(nvpc) :: cvol
      REAL(KIND=rsh)                 :: cvolsed, cvolsangrv, fracvolcum, diarepres, &
                                        voidratio, diamstarrep, wsoulsby, somcmud, crelmud, cvolrelmud, &
                                        permeab_e

   !! * executable statement
   !!   --------------------
      sigmapsg(:) = 0.0_rsh
      stateconsol(:) = 0.0_rsh

      DO k = ksmi(i, j), ksma(i, j)
         cvol(:) = 0.0_rsh
         cvolsed = 0.0_rsh
         DO iv = igrav1, isand2
            cvol(iv) = cv_sed(iv, k, i, j)/ros(iv)
            cvolsed = cvolsed + cvol(iv)
         END DO
         cvolsangrv = cvolsed
         somcmud = 0.0_rsh
         DO iv = isand2 + 1, nvpc
            cvol(iv) = cv_sed(iv, k, i, j)/ros(iv)
            cvolsed = cvolsed + cvol(iv)
            somcmud = somcmud + cv_sed(iv, k, i, j)
         END DO

         !  permeability with voidratio:
         voidratio = poro(k, i, j)/(1.0000001_rsh - poro(k, i, j))
         voidratio = MAX(voidratio, 0.0_rsh)
         permeab_e = 2.0e-9_rsh*voidratio**3.7_rsh   ! best param for Co<120 kg/m3 (Grasso et al., Ocean Dynamics 2014)

         !  permeability with cvolrelmud (relative volumic concentration of mud, cvolrelmud=cvolmud/(1-cvolsand), cf. Merckelbach & Kranenburg, 2004)
         crelmud = somcmud/(1.0_rsh - cvolsangrv)
         cvolrelmud = crelmud/ros(1)
     !!!FG(06/03/2015) to correct the case where cvolrelmud is too small (Cvolrelmud = 0.01 -> Crelmud = 26 g/l -> permeab = 4 m/s)
         IF (cvolrelmud .LE. 0.01) THEN
            permeab(k) = permeab_e
         ELSE
            permeab(k) = xperm1*cvolrelmud**xperm2
         END IF

!     !  minimalisation of permeability
         permeab(k) = MIN(permeab(k), permeab_e, (1.0_rsh + voidratio)*0.0001_rsh/1.65_rsh)   ! equivalent permeability for ws=0.1 mm/s

         !  effective stress :
         icond = 1
         DO iv = igrav1, isand2
            icond = icond*MAX(0.0_rsh, 100.0_rsh*(cvolmaxsort - cvol(iv) - .02_rsh))
         END DO
         IF (cvolsed .LE. cvolmaxmel .AND. icond .NE. 0) THEN
            sigmapsg(k) = xsigma1/g*cvolrelmud**xsigma2 !FG(04/09/2013) to use Merckelback & Kranenburg s (2004) formulation
            stateconsol(k) = 1.0_rsh
         ELSE
            !    in this case, the effective stress is maximum,
            !    but porewater overpressure is zero :
            stateconsol(k) = 0.0_rsh
         END IF
      END DO

   END SUBROUTINE sed_mustang_constitutivrel
 !!==============================================================================

   SUBROUTINE mustang_manage_active_layer(i, j, ksmax &
                                          , flx_s2w_eroij &
                                          , phieau_ero_ij &
                                          )
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_manage_active_layer  ***
      !&E
      !&E ** Purpose : compute the active layer thickness and update its composition
      !&E
      !&E ** Description : 0D
      !&E                  variables OUT : ksmax,dzs_activelayer_comp, dzs, poro
      !&E                                  c_sedtot,poro_mud,crel_mud,cv_sed
      !&E                  variables IN : ksmi,ksmax,diam_sed, cv_sed,stresscri0
      !&E                         k1HW97,tauskin(i,j),k2HW97,coef_frmudcr1,frmudcr2
      !&E                         isitcohesive,dzs
      !&E                         c_sedtot,poro,poro_mud,crel_mud,
      !&E
      !&E ** Called by :  sed_mustang__erosion
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN) :: i, j
      INTEGER, INTENT(INOUT) :: ksmax

      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT)  ::  flx_s2w_eroij
      REAL(KIND=rsh), INTENT(INOUT) ::   phieau_ero_ij

   !! * Local declaration
      INTEGER :: iv, ksmin, ksmaxa, nb_iter_aclay
      REAL(KIND=rsh) :: diamsan, somsan, frmudcr_fusion, &
                        dzs_activelayer_comp, dzs_excess, dzsa, &
                        dzsr, c_sedtotr, poror, poro_mudr, crel_mudr, &
                        somgravsan, diamgravsan, critstresgravsan
      REAL(KIND=rsh), DIMENSION(nvpc):: frac_sed
      REAL(KIND=rsh), DIMENSION(-1:nv_tot) :: cv_sedr
      LOGICAL :: l_ksmaxm1_cohesive, l_stop_fusion_in_activelayer
   !!---------------------------------------------------------------------------
   !! * Executable part

      ksmin = ksmi(i, j)

      ! A boolean l_stop_fusion_in_activelayer (initially at false) is introduced to manage the fusion
      ! within the active layer and to prevent the final number of iteration (potentially time consuming)

      l_stop_fusion_in_activelayer = .FALSE.
      nb_iter_aclay = 0
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!! INITIALISATION !!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! First, this boolean needs to be initialiased according to different criteria which are:
      ! (1) the ksmax layer thickness (initial or post fusion) does not exceed the theorical one
      !                                       computed from Harris and Wiberg (1997) formulation
      ! (2) the ksmax-1 layer is not cohesive
      ! (3) ksmax-1 > ksmin (because the ksmin layer is never eroded)

      ! If one of the three criteria is not respected, l_stop_fusion_in_activelayer=.TRUE. and
      !                   the ksmax layer will be our active layer and no fusion process occurs

      ! --> Criterion (1)

      CALL mustang_comp_diamgravsan(cv_sed(:, ksmax, i, j), diamgravsan, somgravsan)
      critstresgravsan = 0.0_rsh
      DO iv = igrav1, isand2
         critstresgravsan = critstresgravsan + stresscri0(iv)*cv_sed(iv, ksmax, i, j)
      END DO
      critstresgravsan = MAX(critstresgravsan/(somgravsan + epsilon_mustang), stresscri0(isand2))

      ! With this formulation, the active layer thickness cannot be lower than 6 times the diameter
      !       of the finest sand (0.6 mm in the SEINE configuration)
      ! tauskin in dy/cm2 and diam in cm in this formula
      dzs_activelayer_comp = (k1HW97*10.0_rsh*MAX(tauskin(i, j) - critstresgravsan, 0.0_rsh)) + (k2HW97*diamgravsan*100.0_rsh)
      dzs_activelayer_comp = dzs_activelayer_comp/100.0_rsh ! .. now dzs in m

      IF (dzs(ksmax, i, j) .GE. dzs_activelayer_comp) l_stop_fusion_in_activelayer = .TRUE.

      ! --> Criterion (2) : ne devrait on pas prendre en compte le gravier ??
      ! FD+PLH 202112 Attention: critère frmudcr_fusion calculé à partir de la couche active (i.e. ksmax)
      !
      frmudcr_fusion = mustang_comp_frmudcr1(diamgravsan, fusion_para_activlayer)
      l_ksmaxm1_cohesive = isitcohesive(cv_sed(:, ksmax - 1, i, j), frmudcr_fusion)
      ! return l_ksmaxm1_cohesive=.TRUE. if frmud(ksmax-1) >= frmudcr_fusion
      IF (l_ksmaxm1_cohesive) l_stop_fusion_in_activelayer = .TRUE.

      ! --> Criterion 3

      IF (ksmax - 1 .EQ. ksmin) l_stop_fusion_in_activelayer = .TRUE.

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!! FUSION IN ACTIVE LAYER !!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! While l_stop_fusion_in_activelayer=.FALSE. according to the 3 criteria, fusion in surficial sediment continues

      ! Updates at each iteration :
      !   > the ksmax, composition, and thickness of the fusioned layer by accounting of the new porosity computation
      !   > Active layer thickness from the new ksmax layer composition
      !   > Boolean l_stop_fusion_in_activelayer

      DO WHILE (.NOT. l_stop_fusion_in_activelayer)

         nb_iter_aclay = nb_iter_aclay + 1

         dzs_excess = dzs(ksmax, i, j) + dzs(ksmax - 1, i, j) - dzs_activelayer_comp

         ! In this case, the fusion process is stopped to prevent the final number of iteration (potentially time consuming)
         IF (dzs(ksmax, i, j) + dzs(ksmax - 1, i, j) .GT. dzs_activelayer_comp) THEN
            l_stop_fusion_in_activelayer = .TRUE.

            IF (dzs_excess .GT. dzsmin) THEN

               ! We keep in memory the excess of the layer ksmax-1 that will be added after fusion below the new layer ksmax
               dzsr = dzs_excess
               cv_sedr(:) = cv_sed(:, ksmax - 1, i, j)
               c_sedtotr = c_sedtot(ksmax - 1, i, j)
               poror = poro(ksmax - 1, i, j)
               poro_mudr = poro_mud(ksmax - 1, i, j)
               crel_mudr = crel_mud(ksmax - 1, i, j)

               ! The thickness of the ksmax-1 layer is reduced to that necessary to satisfy the active layer criterion
               ! (concentrations, porosite, crelmud .. remain unchanged)
               dzs(ksmax - 1, i, j) = dzs_activelayer_comp - dzs(ksmax, i, j)

               ! Ksmax layer is fused with this part of ksmax-1 to satisfy the active layer criterion
               !  computing new cv_sed, including  dissolved variables conc, and IWS fluxes and water fluxes
               CALL mustang_merge_surflayers(i, j, ksmax &
                                             , flx_s2w_eroij &
                                             , phieau_ero_ij &
                                             )

               ! We add dzs_excess corresponding to the excedent in the initial ksmax-1 layer below the ksmax layer
               ksmaxa = ksmax
               ksmax = ksmax + 1

               ! the layer ksmax is set to +1
               dzs(ksmax, i, j) = dzs(ksmaxa, i, j)
               cv_sed(:, ksmax, i, j) = cv_sed(:, ksmaxa, i, j)
               c_sedtot(ksmax, i, j) = c_sedtot(ksmaxa, i, j)
               poro(ksmax, i, j) = poro(ksmaxa, i, j)
               poro_mud(ksmax, i, j) = poro_mud(ksmaxa, i, j)
               crel_mud(ksmax, i, j) = crel_mud(ksmaxa, i, j)

               ! We add the excedent in the new layer at ksmax-1
               dzs(ksmaxa, i, j) = dzsr
               cv_sed(:, ksmaxa, i, j) = cv_sedr(:)
               c_sedtot(ksmaxa, i, j) = c_sedtotr
               poro(ksmaxa, i, j) = poror
               poro_mud(ksmaxa, i, j) = poro_mudr
               crel_mud(ksmaxa, i, j) = crel_mudr

            ELSE

           !!! Fusion of the two upper layers
               !  computing new cv_sed, including  dissolved variables conc, and IWS fluxes and water fluxes
               CALL mustang_merge_surflayers(i, j, ksmax &
                                             , flx_s2w_eroij &
                                             , phieau_ero_ij &
                                             )
            END IF
         ELSE
       !!! Fusion of the two upper layers
            !  computing new cv_sed, including  dissolved variables conc, and IWS fluxes and water fluxes
            CALL mustang_merge_surflayers(i, j, ksmax &
                                          , flx_s2w_eroij &
                                          , phieau_ero_ij &
                                          )

         END IF

     !!! Update of l_stop_fusion_in_activelayer according to the 3 criteria (see above initialisation section)
         ! If one of the three criteria is not respected, l_stop_fusion_in_activelayer=.TRUE. and
         !                   the ksmax layer will be our active layer and no fusion process occurs

         ! --> Criterion (1)

         CALL mustang_comp_diamgravsan(cv_sed(:, ksmax, i, j), diamgravsan, somgravsan)
         critstresgravsan = 0.0_rsh
         DO iv = igrav1, isand2
            critstresgravsan = critstresgravsan + stresscri0(iv)*cv_sed(iv, ksmax, i, j)
         END DO
         critstresgravsan = MAX(critstresgravsan/(somgravsan + epsilon_mustang), stresscri0(isand2))

         ! With this formulation, the active layer thickness cannot be lower than 6 times the diameter of the finnest sand
         !                          (0.6 mm in the SEINE configuration)
         dzs_activelayer_comp = (k1HW97*10.0_rsh*MAX(tauskin(i, j) - critstresgravsan, 0.0_rsh)) + (k2HW97*diamgravsan*100.0_rsh)
         ! tauskin in dy/cm2 and diam in cm
         dzs_activelayer_comp = dzs_activelayer_comp/100.0_rsh ! .. now dzs in m

         IF (dzs(ksmax, i, j) .GE. dzs_activelayer_comp) l_stop_fusion_in_activelayer = .TRUE.

         ! --> Criterion (2)

         frmudcr_fusion = mustang_comp_frmudcr1(diamgravsan, fusion_para_activlayer)
         l_ksmaxm1_cohesive = isitcohesive(cv_sed(:, ksmax - 1, i, j), frmudcr_fusion)
         ! return l_ksmaxm1_cohesive=.TRUE. if frmud(ksmax-1) >= frmudcr_fusion
         IF (l_ksmaxm1_cohesive) l_stop_fusion_in_activelayer = .TRUE.

         ! --> Criterion 3

         IF (ksmax - 1 .EQ. ksmin) l_stop_fusion_in_activelayer = .TRUE.

      END DO ! while l_stop_fusion_in_activelayer==.FALSE.

      IF (l_outsed_theoric_active_layer) var2D_theoric_active_layer(i, j) = dzs_activelayer_comp ! dzs_aclay_comp_save

   END SUBROUTINE mustang_manage_active_layer
  !!==============================================================================
   SUBROUTINE mustang_fuse_two_layers(i, j, ksmax, ksmaxa, mass_sed_k, code, &
                                      flx_s2w_eroij, phieau_ero_ij)
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_fuse_two_layers  ***
      !&E
      !&E ** Purpose : fuse the sediment of layer ksmaxa into layer ksmax
      !&E              (poro, poro_mud, crel_mud, cv_sed, c_sedtot), then clear
      !&E              ksmaxa
      !&E
      !&E ** Description : shared by mustang_merge_surflayers and
      !&E              mustang_manage_small_mass_in_ksmax, which only differ in
      !&E              where mass_sed_k (layer ksmaxa's per-species mass) comes
      !&E              from and in the IWS flux event code (see
      !&E              mustang_eval_dissvar_IWSflux : code=4 for active-layer
      !&E              formation, code=8 otherwise)
      !&E
      !&E ** Called by :  mustang_merge_surflayers, mustang_manage_small_mass_in_ksmax
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)        :: i, j, ksmax, ksmaxa, code
      REAL(KIND=rsh), DIMENSION(nvp), INTENT(IN) :: mass_sed_k

      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT)  ::  flx_s2w_eroij
      REAL(KIND=rsh), INTENT(INOUT) ::   phieau_ero_ij

   !! * Local declaration
      INTEGER :: iv
      REAL(KIND=rsh) :: dzsa, dzsam1, &
                        massmud_k, massmud_km1, massmud_tot, poro_kij, &
                        poroa, poroam1, poro_mud_new, mass_tot, &
                        dzsi, crel_mud_new, sommud_new, cvolgrvsan_new

      REAL(KIND=rsh), DIMENSION(nvp) :: mass_sed
      REAL(KIND=rsh), DIMENSION(nvpc):: frac_sed
      REAL(KIND=rsh) :: porowater1, porowater2, porowater_new
   !!---------------------------------------------------------------------------
   !! * Executable part

      dzsa = dzs(ksmaxa, i, j)
      dzsam1 = dzs(ksmax, i, j)

      poroa = poro(ksmaxa, i, j)
      poroam1 = poro(ksmax, i, j)

      IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
         ! for  dissolved concentrations et fluxes estimation
         porowater1 = poroa*dzsa
         porowater2 = poroam1*dzsam1
      END IF

      massmud_k = 0.0_rsh
      massmud_km1 = 0.0_rsh
      DO iv = imud1, imud2
         massmud_k = massmud_k + mass_sed_k(iv)
         massmud_km1 = massmud_km1 + cv_sed(iv, ksmax, i, j)*dzsam1
      END DO
      massmud_tot = massmud_k + massmud_km1

      ! crel_mud/poro_mud of the merged layer are recomputed directly from
      ! the merged mud concentration and non-mud (gravel+sand) volume
      ! fraction, exactly as mustang_merge_bottomlayers / sed_mustang_split_surflayer /
      ! sed_mustang_consol_diff_bioturb do
      IF (massmud_tot .GT. 0.0_rsh) THEN
         sommud_new = massmud_tot/(dzsa + dzsam1)
         cvolgrvsan_new = 0.0_rsh
         DO iv = igrav1, isand2
            cvolgrvsan_new = cvolgrvsan_new + (mass_sed_k(iv) + cv_sed(iv, ksmax, i, j)*dzsam1) &
                             /(dzsa + dzsam1)/ros(iv)
         END DO
         crel_mud_new = sommud_new/(1.0_rsh - cvolgrvsan_new)
         poro_mud_new = 1.0_rsh - sommud_new/ros(1)
      ELSE
         poro_mud_new = 0.0_rsh
         crel_mud_new = 0.0_rsh
      END IF

      mass_tot = 0.0_rsh
      DO iv = igrav1, imud2
         mass_sed(iv) = mass_sed_k(iv) + cv_sed(iv, ksmax, i, j)*dzsam1
         mass_tot = mass_tot + mass_sed(iv)
      END DO

      DO iv = igrav1, imud2
         frac_sed(iv) = mass_sed(iv)/mass_tot
      END DO

      ! fusion of two known layers: thickness is just dzsa+dzsam1 (exact,
      ! no erosion-style skeleton clamp needed), expressed here by reusing
      ! mustang_porosity with ddzs=-dzsam1 (negative = growing/merging
      ! instead of thinning) and cvolgrv=0.0 (disables the gravel-skeleton
      ! floor, irrelevant when merging) - see mustang_porosity docstring
      CALL mustang_porosity(frac_sed, poro_mud_new, crel_mud_new, mass_tot, &
                            dzsa, -dzsam1, 0.0_rsh, mass_sed(1:nvpc), &
                            poro_kij, dzs(ksmax, i, j))

      dzsi = 1.0_rsh/dzs(ksmax, i, j)
      crel_mud(ksmax, i, j) = crel_mud_new
      poro(ksmax, i, j) = poro_kij
      poro_mud(ksmax, i, j) = poro_mud_new
      DO iv = 1, nvpc
         cv_sed(iv, ksmax, i, j) = mass_sed(iv)*dzsi
      END DO

      ! non constitutive particulate variables
      DO iv = nvpc + 1, nvp
         cv_sed(iv, ksmax, i, j) = (mass_sed_k(iv) + cv_sed(iv, ksmax, i, j)*dzsam1)*dzsi
      END DO

      IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
         ! dissolved variable in pore waters and water fluxes at the interface
         ! --------------------------------------------------------------------
         !  ==> flx_s2w and cv_sed and phieau_s2w
         porowater_new = poro(ksmax, i, j)*dzs(ksmax, i, j)
         CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, code, &
                                           phieau_ero_ij=phieau_ero_ij, &
                                           flx_s2w_eroij=flx_s2w_eroij, &
                                           porowater1=porowater1, &
                                           cv_sed1=cv_sed(-1:nv_adv, ksmaxa, i, j), &
                                           porowater2=porowater2, &
                                           cv_sed2=cv_sed(-1:nv_adv, ksmax, i, j), &
                                           porowater_new=porowater_new)
      END IF

      c_sedtot(ksmax, i, j) = 0.0_rsh
      DO iv = 1, nv_use ! nv_use=nvp
         c_sedtot(ksmax, i, j) = c_sedtot(ksmax, i, j) + cv_sed(iv, ksmax, i, j)*typart(iv)
      END DO

      ! layer ksmaxa (the pre-fusion layer that has been folded into ksmax
      ! above) is now vacated; clear it so dzs/poro/cv_sed/c_sedtot don't
      ! stay stale there
      dzs(ksmaxa, i, j) = 0.0_rsh
      poro(ksmaxa, i, j) = 0.0_rsh
      poro_mud(ksmaxa, i, j) = 0.0_rsh
      crel_mud(ksmaxa, i, j) = 0.0_rsh
      cv_sed(:, ksmaxa, i, j) = 0.0_rsh
      c_sedtot(ksmaxa, i, j) = 0.0_rsh

   END SUBROUTINE mustang_fuse_two_layers
  !!==============================================================================
   SUBROUTINE mustang_merge_surflayers(i, j, ksmax &
                                       , flx_s2w_eroij &
                                       , phieau_ero_ij &
                                       )
      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_merge_surflayers  ***
      !&E
      !&E ** Purpose : fusion of two surficial sediment layers accounting for new
      !&E              computation of porosity
      !&E
      !&E ** Description : thin wrapper around mustang_fuse_two_layers: layer
      !&E              ksmax's per-species mass is built directly from state
      !&E              here; IWS flux
      !&E              event code=4 (active-layer formation)
      !&E                  variables OUT : ksmax, dzs, poro,poro_mud,crel_mud, cv_sed
      !&E                  variables IN : ksmi,ksmax,dzs, poro,poro_mud,crel_mud,
      !&E
      !&E ** Called by :  mustang_manage_active_layer
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)        :: i, j
      INTEGER, INTENT(INOUT)     :: ksmax

      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT)  ::  flx_s2w_eroij
      REAL(KIND=rsh), INTENT(INOUT) ::   phieau_ero_ij

   !! * Local declaration
      INTEGER :: iv, ksmaxa
      REAL(KIND=rsh), DIMENSION(nvp) :: mass_sed_k
   !!---------------------------------------------------------------------------
   !! * Executable part

      ksmaxa = ksmax
      DO iv = 1, nvp
         mass_sed_k(iv) = cv_sed(iv, ksmaxa, i, j)*dzs(ksmaxa, i, j)
      END DO

      ksmax = ksmax - 1
      CALL mustang_fuse_two_layers(i, j, ksmax, ksmaxa, mass_sed_k, 4, &
                                   flx_s2w_eroij, phieau_ero_ij)

   END SUBROUTINE mustang_merge_surflayers
  !!==============================================================================

   SUBROUTINE mustang_comp_eros_flx_indep(i, j, ksmax, &
                                          om_r, on_r, flx_bxij, flx_byij, &
                                          ubar, vbar, &
                                          sed_eros_flx_class_by_class)
      !&E--------------------------------------------------------------------------
      !&E                 *** mustang_comp_eros_flx_indep  ***
      !&E
      !&E ** Purpose : Non-cohesive class independent erosion
      !&E
      !&E ** Description : 0D
      !&E         variables IN : ubar,vbar,
      !&E                        E0_sand,ksmax,cv_sed,c_sedtot,diam_sed
      !&E                        l_peph_suspension, stresscri0, tauskin
      !&E                        l_fsusp,ws_sand, n_eros_sand,n_eros_mud
      !&E                        crel_mud, tau_cri_mud_option_eroindep
      !&E                        x1toce_mud,x2toce_mud,E0_mud_para_indep,E0_mud
      !&E
      !&E         variables OUT : sed_eros_flx_class_by_class
      !&E
      !&E ** Called by :  sed_erosion
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN) :: i, j, ksmax
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(OUT) :: sed_eros_flx_class_by_class
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(IN)              :: flx_bxij
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(IN)              :: flx_byij
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)      :: om_r
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(IN)      :: on_r
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: ubar
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, 1:4), INTENT(IN)   :: vbar

   !! * Local declaration
      INTEGER                  :: iv, jiv
      REAL(KIND=rsh), PARAMETER :: m = 0.6_rsh ! for hinding / exposure processes
      REAL(KIND=rsh)           :: ph, pe, pephm_fcor, sed_eros_flxsand, frac_sand
      REAL(KIND=rsh)           :: c_sed_tot, sommud, cvolinigrv, cvolinisan, cmudr, tauc_mud, speed, fsusp
      REAL(KIND=rsh)           :: somsan, toce_meansan, toce_minsan, E0_mud_loc
      REAL(KIND=rsh), DIMENSION(isand1:isand2) :: toce_sand
      REAL(KIND=rsh), DIMENSION(nvpc)          :: frac_sed, toce_loc
      REAL(KIND=rsh), DIMENSION(nvp)           :: E0_sand_loc

   !!---------------------------------------------------------------------------
   !! * Executable part
      ! Needs to be initialised here
      sed_eros_flx_class_by_class(:) = 0.0_rsh

      ! Critical shear stress for each class based on masking / exposure processes
      toce_loc(:) = 0.0_rsh

      E0_sand_loc(:) = E0_sand(:)

      DO iv = igrav1, imud2
         frac_sed(iv) = cv_sed(iv, ksmax, i, j)/c_sedtot(ksmax, i, j)
      END DO

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!! SANDY SEDIMENTS        !!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      DO iv = isand1, isand2

     !!! Critical shear stress toce in N/m2
         IF (l_peph_suspension) THEN
            ph = 0.0_rsh
            pe = 0.0_rsh
            ! Hindering / exposure coefficients for sediment class iv, ph and pe, respectively
            DO jiv = 1, isand2 ! imud2 ou isand2 --> reflechir --> preference pour isand2
               ph = ph + (diam_sed(jiv)/(diam_sed(jiv) + diam_sed(iv)))* &
                    (max(0.0_rsh, cv_sed(jiv, ksmax, i, j))/(max(epsilon_mustang, c_sedtot(ksmax, i, j))))
               pe = pe + (diam_sed(iv)/(diam_sed(jiv) + diam_sed(iv)))* &
                    (max(0.0_rsh, cv_sed(jiv, ksmax, i, j))/(max(epsilon_mustang, c_sedtot(ksmax, i, j))))
            END DO
            pephm_fcor = (pe/ph)**(-m)
            toce_loc(iv) = stresscri0(iv)*pephm_fcor
            IF (l_outsed_pephm_fcor) var2D_pephm_fcor(iv, i, j) = pephm_fcor
         ELSE
            toce_loc(iv) = stresscri0(iv)
         END IF

         IF (l_outsed_toce) var2D_toce(iv, i, j) = toce_loc(iv)  ! toce_save

         IF (tauskin(i, j) .GT. toce_loc(iv)) THEN

            ! fsusp is the suspension part of the whole iv transport (suspension + bedload) according to Wu and Lin (2014)
            ! It is applied to E0_sand parameter to prevent any overestimation of sediment transport in the event that
            !      bedload & suspension are accounted for
            ! Warning tauskin suspension = tauskin bedload while different in Wu and Lin

            IF (l_bedload .and. l_fsusp .and. iv .le. ibedload2) THEN
               speed = SQRT(ubar(i + 1, j, knew)**2 + vbar(i, j + 1, knew)**2)
               fsusp = (0.0000262_rsh*((speed/ws_sand(iv))**1.74_rsh))/ &
                       ((0.0000262_rsh*((speed/ws_sand(iv))**1.74_rsh)) &
                        + (0.0053_rsh*(tauskin(i, j)/toce_loc(iv) - 1.0_rsh)**0.46_rsh))
               E0_sand_loc(iv) = fsusp*E0_sand_loc(iv)
               IF (l_outsed_fsusp) var2D_fsusp(iv, i, j) = fsusp ! check output
            END IF

       !!! Compute of erosion flux sed_eros_flx_class_by_class in kg/m2/s
            ! As already mentioned in paramustang, if E0_sand_option == 3,
            !  n_eros_sand should be equal to 1.7 (to be consistent with Wu and Lin formulation)

            sed_eros_flx_class_by_class(iv) = MF*frac_sed(iv)*E0_sand_loc(iv) &
                                              *((tauskin(i, j)/toce_loc(iv)) - 1.0_rsh)**n_eros_sand

         END IF

      END DO

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   !!!!!!!!! MUDDY SEDIMENTS    !!!!!!!!!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      IF (.NOT. l_eroindep_mud) THEN
     !! mud erosion is proportional to total sand erosion
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
         sed_eros_flxsand = 0.0_rsh
         frac_sand = 0.0_rsh
         DO iv = isand1, isand2
            sed_eros_flxsand = sed_eros_flxsand + sed_eros_flx_class_by_class(iv) &
                               + ABS(flx_bxij(iv)/om_r(i, j)) + ABS(flx_byij(iv)/on_r(i, j))
            frac_sand = frac_sand + frac_sed(iv)
         END DO

         DO iv = imud1, imud2
            sed_eros_flx_class_by_class(iv) = (frac_sed(iv)/(frac_sand + 0.01_rsh))*sed_eros_flxsand
            IF (l_outsed_toce) var2D_toce(iv, i, j) = 0.0_rsh  ! toce_save
         END DO

      ELSE
     !! mud erosion is independent of sand erosion
     !! depend of tau_cri and choised options
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

         cmudr = crel_mud(ksmax, i, j)

        !!!! *** Critical shear stress *** !!!!

         ! 4 options to compute critical shear stress for mud erosion
         ! 0- Default --> =f(cmudr)
         IF (tau_cri_mud_option_eroindep .EQ. 0) THEN
            tauc_mud = (x1toce_mud*cmudr**x2toce_mud)
            tauc_mud = max(tauc_mud, 0.00005_rsh)
         END IF

         ! 1-
         IF (tau_cri_mud_option_eroindep .EQ. 1) THEN

            somsan = 0.0_rsh
            toce_meansan = 0.0_rsh
            DO iv = isand1, isand2
               somsan = somsan + cv_sed(iv, ksmax, i, j)
               toce_meansan = toce_meansan + toce_loc(iv)*cv_sed(iv, ksmax, i, j)
            END DO

            IF (somsan .GT. epsilon_mustang) THEN
               tauc_mud = toce_meansan/somsan
            ELSE
               tauc_mud = (x1toce_mud*cmudr**x2toce_mud) + 0.00005_rsh
            END IF

         END IF

         ! 2-
         IF (tau_cri_mud_option_eroindep .EQ. 2) THEN
            toce_sand(:) = 0.0_rsh
            DO iv = isand1, isand2
               toce_sand(iv) = (toce_loc(iv)*cv_sed(iv, ksmax, i, j))/(cv_sed(iv, ksmax, i, j) + epsilon_mustang)
            END DO
            toce_minsan = minval(toce_sand)
            IF (toce_minsan .NE. 0.0_rsh) THEN
               tauc_mud = toce_minsan
            ELSE
               tauc_mud = (x1toce_mud*cmudr**x2toce_mud) + 0.00005_rsh
            END IF
         END IF

         ! 3-
         IF (tau_cri_mud_option_eroindep .EQ. 3) THEN
            tauc_mud = min((x1toce_mud*cmudr**x2toce_mud) + 0.00005_rsh, stresscri0(isand2))
         END IF

        !!!! *** Erodibility parameter *** !!!!
         E0_mud_loc = E0_mud_para_indep*E0_mud

         DO iv = imud1, imud2
            sed_eros_flx_class_by_class(iv) = MF*frac_sed(iv)*E0_mud_loc* &
                                              MAX((tauskin(i, j)/tauc_mud) - 1.0_rsh, 0.0_rsh)**n_eros_mud

            IF (l_outsed_toce) var2D_toce(iv, i, j) = tauc_mud  ! toce_save

         END DO

      END IF

   END SUBROUTINE mustang_comp_eros_flx_indep
  !!==============================================================================

   SUBROUTINE mustang_borne_and_apply_erosion_tot(i, j, ksmax, flx_bxij, flx_byij, &
                                                  flx_s2w_eroij, &
                                                  phieau_ero_ij, &
                                                  sed_eros_flx_class_by_class, dt1, dt_ero)

      !&E--------------------------------------------------------------------------
      !&E                 *** mustang_borne_and_apply_erosion_tot  ***
      !&E
      !&E ** Purpose : limitation of erosion and bedload extraction fluxes
      !&E              that can not exceed the mass available in the surface layer
      !&E
      !&E ** Description : 0D
      !&E         variables IN : ksmax,dt1, dzs, cv_sed, crel_mud
      !&E                        ros

      !&E         variables OUT : flx_bxij,flx_byij,sed_eros_flx_class_by_class
      !&E                          dt_ero, crel_mud, poro, dzs, cv_sed, dzsmin,
      !&E                          c_sedtot, poro_mud, ksmax
      !&E
      !&E ** Called by :  sed_erosion
      !&E
      !&E--------------------------------------------------------------------------

      !! * Arguments
      INTEGER, INTENT(IN) :: i, j
      INTEGER, INTENT(INOUT) :: ksmax
      REAL(KIND=rsh), INTENT(IN) :: dt1
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(INOUT) :: flx_bxij, flx_byij, sed_eros_flx_class_by_class
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(OUT)          :: dt_ero
      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT)   :: flx_s2w_eroij
      REAL(KIND=rsh), INTENT(INOUT)                         :: phieau_ero_ij

      !! * Local declarations
      INTEGER:: iv, ivp_assoc
      REAL(KIND=rsh) :: flx_tot, dzsa, mass_tot
      REAL(KIND=rsh), DIMENSION(1:nvp) :: mass_avail, ero_tot, massinactivlayer, massinactivlayer_ini
      REAL(KIND=rsh), DIMENSION(1:nvpc) :: frac_sed
      LOGICAL, DIMENSION(1:nvp) :: l_empty
      REAL(KIND=rsh) :: poroa, porowater_new, porowater1

      dzsa = dzs(ksmax, i, j)
      IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
         poroa = poro(ksmax, i, j)
      END IF
      ! Initial mass in active layer for sediment class iv
      DO iv = 1, nvp
         massinactivlayer(iv) = cv_sed(iv, ksmax, i, j)*dzsa
      END DO

      massinactivlayer_ini(:) = massinactivlayer(:)

      l_empty(:) = .FALSE.
      ero_tot(:) = 0.0_rsh ! needs to be initialised

      DO iv = 1, nvpc

         IF (cv_sed(iv, ksmax, i, j) .LE. 0.0_rsh) THEN ! no mass to erode (or numerical noise <= 0) : avoid division by zero below

            flx_bxij(iv) = 0.0_rsh
            flx_byij(iv) = 0.0_rsh
            sed_eros_flx_class_by_class(iv) = 0.0_rsh

            dt_ero(iv) = 0.0_rsh
            massinactivlayer(iv) = 0.0_rsh

         ELSE

            flx_tot = ABS(flx_bxij(iv)*on_r(i, j)) &
                      + ABS(flx_byij(iv)*om_r(i, j)) &
                      + sed_eros_flx_class_by_class(iv)*surf_cell(i, j) ! kg/s
            mass_avail(iv) = cv_sed(iv, ksmax, i, j)*dzs(ksmax, i, j)*surf_cell(i, j)

            IF (flx_tot*dt1 .GE. mass_avail(iv)) THEN
               l_empty(iv) = .TRUE.
               dt_ero(iv) = mass_avail(iv)/flx_tot
            ELSE
               !l_empty(iv)=.FALSE.
               dt_ero(iv) = dt1
            END IF

            ! Updating erosion/bedload fluxes according to available sediment masses in active layer !!
            ! Unit changes (kg/m2/s or kg/m/s --> kg)

            sed_eros_flx_class_by_class(iv) = sed_eros_flx_class_by_class(iv)*surf_cell(i, j)*dt_ero(iv) ! in kg

            flx_bxij(iv) = dt_ero(iv)*flx_bxij(iv)*on_r(i, j) ! in kg
            flx_byij(iv) = dt_ero(iv)*flx_byij(iv)*om_r(i, j) ! in kg

            ! Updating masses in active layer according to divergence of actual (limited or not) erosion/bedload fluxes
            ero_tot(iv) = sed_eros_flx_class_by_class(iv)
            ero_tot(iv) = ero_tot(iv) + ABS(flx_bxij(iv)) + ABS(flx_byij(iv))
            IF (.NOT. l_empty(iv)) THEN
               massinactivlayer(iv) = (cv_sed(iv, ksmax, i, j)*dzsa) - (ero_tot(iv)/surf_cell(i, j))
            ELSE
               massinactivlayer(iv) = 0.0_rsh
            END IF

         END IF

      END DO

      DO iv = nvpc + 1, nvp
         ivp_assoc = irkm_var_assoc(iv)

         IF (ivp_assoc == 0) THEN
            sed_eros_flx_class_by_class(iv) = massinactivlayer_ini(iv)*surf_cell(i, j)* &
                                              (1.0_rsh - (SUM(massinactivlayer(1:nvpc))/SUM(massinactivlayer_ini(:))))
            flx_bxij(iv) = 0.0_rsh
            flx_byij(iv) = 0.0_rsh
            massinactivlayer(iv) = massinactivlayer_ini(iv) - (sed_eros_flx_class_by_class(iv)/surf_cell(i, j))
         ELSE
            sed_eros_flx_class_by_class(iv) = massinactivlayer_ini(iv)*surf_cell(i, j) &
                                              *(1.0_rsh - (massinactivlayer(ivp_assoc) &
                                                           /(massinactivlayer_ini(ivp_assoc) + epsi30_mustang))) &
                                              *(sed_eros_flx_class_by_class(ivp_assoc)/(ero_tot(ivp_assoc) + epsi30_mustang))
            flx_bxij(iv) = massinactivlayer_ini(iv)*surf_cell(i, j)*(1.0_rsh - &
                                                                     (massinactivlayer(ivp_assoc) &
                                                                      /(massinactivlayer_ini(ivp_assoc) + epsi30_mustang))) &
                           *(flx_bxij(ivp_assoc)/(ero_tot(ivp_assoc) + epsi30_mustang))
            flx_byij(iv) = massinactivlayer_ini(iv)*surf_cell(i, j)*(1.0_rsh - &
                                                                     (massinactivlayer(ivp_assoc) &
                                                                      /(massinactivlayer_ini(ivp_assoc) + epsi30_mustang))) &
                           *(flx_byij(ivp_assoc)/(ero_tot(ivp_assoc) + epsi30_mustang))
            massinactivlayer(iv) = massinactivlayer_ini(iv)*(massinactivlayer(ivp_assoc) &
                                                             /(massinactivlayer_ini(ivp_assoc) + epsi30_mustang))
         END IF
      END DO

      mass_tot = 0.0_rsh
      DO iv = 1, imud2
         mass_tot = mass_tot + massinactivlayer(iv)
      END DO

      IF (mass_tot .GT. 0.0_rsh) THEN

         DO iv = 1, imud2
            frac_sed(iv) = massinactivlayer(iv)/mass_tot
         END DO

         CALL mustang_comp_poro_mixsed(frac_sed, poro_mud(ksmax, i, j), &
                                       crel_mud(ksmax, i, j), poro(ksmax, i, j))

         dzs(ksmax, i, j) = mass_tot/((1.0_rsh - poro(ksmax, i, j))*ros(1))

         IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
            ! dissolved variable in pore waters and water fluxes at the interface
            ! --------------------------------------------------------------------
            !  ==> flx_s2w and cv_sed and phieau_s2w
            ! in the active layer which has been modified by erosion and bedload ==> code 3
            ! dissolved concentrations in this layer unchanged by erosion and bedload
            !  because concentrations in activelayer have been already mixed and = cw_bottom during fusion
            porowater_new = poro(ksmax, i, j)*dzs(ksmax, i, j)
            porowater1 = dzsa*poroa
            CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 3, &
                                              phieau_ero_ij=phieau_ero_ij, &
                                              flx_s2w_eroij=flx_s2w_eroij, &
                                              porowater1=porowater1, &
                                              cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j), &
                                              porowater_new=porowater_new)
         END IF

         ! when ksmax is the floor layer ksmi, there is no layer below to merge
         ! the small residual mass into - accept the thin layer as-is instead
         ! of calling the small-mass fusion
         IF (dzs(ksmax, i, j) .GT. dzsmin .OR. ksmax .EQ. ksmi(i, j)) THEN

            DO iv = 1, nvp
               cv_sed(iv, ksmax, i, j) = massinactivlayer(iv)/dzs(ksmax, i, j)
            END DO

            c_sedtot(ksmax, i, j) = mass_tot/dzs(ksmax, i, j)

         ELSE

            CALL mustang_manage_small_mass_in_ksmax(i, j, ksmax, &
                                                    phieau_ero_ij, flx_s2w_eroij, &
                                                    massinactivlayer)

         END IF

      ELSE
         !print *,'Total erosion of the ksmax layer'
         ! et que deviennent les particulaires non constitutives ?

         IF (l_diss_insed .OR. l_fluxwat_IWS) THEN
            ! dissolved variable in pore waters and water fluxes at the interface
            ! --------------------------------------------------------------------
            !  ==> flx_s2w and phieau_s2w
            ! layer elimination ==> code 1
            porowater1 = dzsa*poroa
            CALL mustang_eval_dissvar_IWSflux(i, j, ksmax, 1, &
                                              phieau_ero_ij=phieau_ero_ij, &
                                              flx_s2w_eroij=flx_s2w_eroij, &
                                              porowater1=porowater1, &
                                              cv_sed1=cv_sed(-1:nv_adv, ksmax, i, j))
         END IF
         dzs(ksmax, i, j) = 0.0_rsh
         cv_sed(:, ksmax, i, j) = 0.0_rsh
         c_sedtot(ksmax, i, j) = 0.0_rsh
         poro(ksmax, i, j) = 0.0_rsh
         poro_mud(ksmax, i, j) = 0.0_rsh
         crel_mud(ksmax, i, j) = 0.0_rsh

         ksmax = ksmax - 1

      END IF

! To see later
!     DO iv=imud2+1,nvp
!       ivp_assoc=irkm_var_assoc(iv)
!       flx_bxij(iv)=flx_bxij(ivp_assoc)*cv_sed(iv,ksmax,i,j)/cv_sed(ivp_assoc,ksmax,i,j)
!       flx_byij(iv)=flx_byij(ivp_assoc)*cv_sed(iv,ksmax,i,j)/cv_sed(ivp_assoc,ksmax,i,j)
!       sed_eros_flx_class_by_class(iv)=sed_eros_flx_class_by_class(ivp_assoc)*cv_sed(iv,ksmax,i,j)/cv_sed(ivp_assoc,ksmax,i,j)
!     END DO

   END SUBROUTINE mustang_borne_and_apply_erosion_tot

  !!==============================================================================
   SUBROUTINE mustang_manage_small_mass_in_ksmax(i, j, ksmax, &
                                                 phieau_ero_ij, flx_s2w_eroij, &
                                                 mass_sed_ijksmax)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_manage_small_mass_in_ksmax  ***
      !&E
      !&E ** Purpose : when sediment masses remaining in ksmax become too small,
      !&E              they are integrated in ksmax-1 layer
      !&E
      !&E ** Description : thin wrapper around mustang_fuse_two_layers: unlike
      !&E              mustang_merge_surflayers, layer ksmax's per-species mass
      !&E              is supplied by the caller (mass_sed_ijksmax) rather than
      !&E              read from state, because ksmax was already partially
      !&E              eroded earlier in the same time step and cv_sed(:,ksmax,..)
      !&E              does not reflect that yet ; IWS flux event code=8
      !&E              (not an active-layer formation)
      !&E
      !&E ** Called by :  sed_mustang_erosion_mixture, mustang_merge_surflayers
      !&E
      !&E--------------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN) :: i, j
      INTEGER, INTENT(INOUT) :: ksmax
      REAL(KIND=rsh), DIMENSION(nvp), INTENT(IN) :: mass_sed_ijksmax

      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT)           :: flx_s2w_eroij
      REAL(KIND=rsh), INTENT(INOUT)                                :: phieau_ero_ij

   !! * Local declaration
      INTEGER :: ksmaxa
   !!---------------------------------------------------------------------------
   !! * Executable part

      ksmaxa = ksmax
      ksmax = ksmax - 1
      CALL mustang_fuse_two_layers(i, j, ksmax, ksmaxa, mass_sed_ijksmax, 8, &
                                   flx_s2w_eroij, phieau_ero_ij)

   END SUBROUTINE mustang_manage_small_mass_in_ksmax

   !!==============================================================================
   SUBROUTINE mustang_comp_poro_mixsed(frac_sed_kij, poro_mud_kij, &
                                       crel_mud_kij, poro_kij)

      !&E--------------------------------------------------------------------------
      !&E                 ***  SUBROUTINE mustang_comp_poro_mixsed  ***
      !&E
      !&E ** Purpose : compute porosity in case of non-cohesive/cohesive sediment mixtures
      !&E
      !&E ** Description : Wooster et al. (2008) and Wu and Li (2017)
      !&E                  poro_option=1 : constant, V1-equivalent (incompatible
      !&E                                  with l_erosion_by_class). This
      !&E                                  routine's own formula for it ignores
      !&E                                  poro_mud/crel_mud state entirely, but
      !&E                                  it is only called directly for a full
      !&E                                  reconfiguration event (e.g. a gravel
      !&E                                  lag), where that flat constant is
      !&E                                  correct; for a partially eroded,
      !&E                                  persisting mixture, mustang_porosity
      !&E                                  bypasses this routine for
      !&E                                  poro_option=1 and derives poro
      !&E                                  directly from the remaining
      !&E                                  composition instead (old V1 behavior,
      !&E                                  compatible with consolidation)
      !&E                  poro_option=2 : Wu and Li (2017) (default, incompatible
      !&E                                  with consolidation)
      !&E                  poro_option=3 : ideal coarse/fine packing mix (always
      !&E                                  compatible with consolidation)
      !&E                  variables OUT : poro,crel_mud
      !&E                  variables IN : frac_sed,psi_sed,Awooster,Bwooster,Bmax_wu
      !&E                                  poro_option,diam_sed,poro_mud,crel_mud,
      !&E
      !&E ** Note : pi must be known
      !&E ** Called by :  fusion_with_poro, manage_small_mass__in_ksmax
      !&E                 borne_and_apply_erosion_tot, effdep, erosion
      !&E
      !&E--------------------------------------------------------------------------

    !! * Arguments
      REAL(KIND=rsh), DIMENSION(1:imud2), INTENT(IN)    :: frac_sed_kij
      REAL(KIND=rsh), INTENT(INOUT)    :: poro_mud_kij
      REAL(KIND=rsh), INTENT(INOUT) :: crel_mud_kij
      REAL(KIND=rsh), INTENT(OUT)   :: poro_kij

    !! * Local declarations
      INTEGER         ::  iv
      REAL(KIND=rsh)  ::  psim, siggeo2, siggeo, stdgeo, &
                         frac_gravsan, diam_gravsan, poro_gravsan, &
                         frac_mud, beta, Nc, n, Rn, P2, Bi, &
                         Term1, Term2, Term3, SumTerm, frac_mud_cr, &
                         f1b, f1c, poro_icp, f2b, f2c, poro_ifp, diam_mud

      REAL(KIND=rsh), DIMENSION(igrav1:isand2) :: frac_noncoh

   !! * Executable part
    !!!!!! Step I - Computation of the porosity associated to the non-cohesive sediment
      !               fraction (i.e. igrav1 --> isand2), using the experimental relation derived
      !               by Wooster et al. (2008) between geometric standard deviation and porosity

      !               REF : Sediment supply and relative size distribution effects on fine sediment
      !                     infiltration into immobile gravels
      !
      !               Remarks : - see Cui et al. (1996) for more details concerning the geometric standard deviation
      !                           computation (hereafter referred to as stdgeo)
      !                         - Awooster = 0.621 and Bwooster = -0.659 in the original paper of Wooster et al. (2008)
      !                         - Representative diameter of muddy particles is set at 31.5 microns (considering a %mud = %<63 microns)

      IF (poro_option .EQ. 1) THEN

         ! V1-equivalent : a single constant porosity, independent of mixture
         ! composition (grain size, mud content) in every regime - matches
         ! old V1 erosion code, which always used this one global packing
         ! constant rather than any composition-dependent formula.
         ! INCOMPATIBLE with l_erosion_by_class (see mustang_compatibility):
         ! per-class erosion needs a composition-dependent law it can
         ! recompute consistently after each class empties out over its own
         ! sub-timestep, which a fixed constant cannot represent.
         poro_kij = 1.0_rsh - cvolmaxsort

      ELSE

         frac_gravsan = 0.0_rsh
         DO iv = igrav1, isand2
            frac_gravsan = frac_gravsan + frac_sed_kij(iv)
         END DO

         IF (frac_gravsan .GT. epsilon_mustang) THEN

            frac_noncoh(:) = 0.0_rsh
            DO iv = igrav1, isand2
               IF (frac_sed_kij(iv) .GT. 0.0001_rsh*epsilon_mustang) THEN
                  frac_noncoh(iv) = frac_sed_kij(iv)/frac_gravsan
               END IF
            END DO

            psim = 0.0_rsh
            DO iv = igrav1, isand2
               psim = psim + (psi_sed(iv)*frac_noncoh(iv))
            END DO

            siggeo2 = 0.0_rsh
            DO iv = igrav1, isand2
               siggeo2 = siggeo2 + (frac_noncoh(iv)*(psi_sed(iv) - psim)**2.0_rsh)
            END DO

            siggeo = siggeo2**(0.5_rsh)
            stdgeo = MAX(1.0_rsh, MIN(2.0_rsh**(siggeo), 4.0_rsh)) ! to remain in ranges of values described by Wooster et al. (2008)

            diam_gravsan = (2.0_rsh**(psim))/1000.0_rsh !psi_sed is computed with diam_sed in mm --> /1e3
            poro_gravsan = Awooster*(stdgeo**(Bwooster))

      !!!!!!

            frac_mud = 0.0_rsh
            DO iv = imud1, imud2
               frac_mud = frac_mud + frac_sed_kij(iv)
            END DO

            ! modif plehir nov 2019
            ! IF (frac_mud .GT. 0.001_rsh .AND. crel_mud_kij .GT. 0.001_rsh) THEN
            frac_mud_cr = crel_mud_kij/ros(1)/(crel_mud_kij/ros(1) + (1 - poro_gravsan)/poro_gravsan)
            IF (frac_mud .GT. frac_mud_cr) THEN

               IF (poro_option .EQ. 2) THEN

          !!!!!! Step II - Computation of the porosity representative of the non-cohesive / cohesive mixture

                  !                REF : Wu and Li (2017); Porosity of bimodal sediment mixture with particle filling

                  ! calcul de diam_mud
                  diam_mud = 0.0_rsh
                  DO iv = imud1, imud2
                     diam_mud = diam_mud + diam_sed(iv)*frac_sed_kij(iv)
                  END DO

                  ! beta : In the configuration where fines particles cover the surface
                  !        of a coarse particle, beta represents the arc angle linking the two
                  !        centers of adjacent fine particles
                  beta = 2.0_rsh*ASIN(diam_mud/(diam_gravsan + diam_mud))

                  ! Nc : Number of fines particles needed to cover the surface of a coarse
                  !      particle
                  Nc = 4.0_rsh*pi/((beta**2.0_rsh)*COS(pi/6.0_rsh))

                  ! n : Minimum number of layers of fine particles required to fill up
                  !     the voids of coarse particles
                  n = 0.1124_rsh*(diam_gravsan/diam_mud)

                  ! Rn : The number of fine particles available to cover a coarse
                  !      particle, which is equal to the ratio of the numbers of
                  !      fine and coarse particles in the sediment mixture
                  Rn = (frac_mud*diam_gravsan**3.)/(frac_gravsan*diam_mud**3.)

                  ! P2 : The probability of a coarse particle contacting with a
                  !      fine particle
                  P2 = (frac_mud/diam_mud)/((frac_gravsan/diam_gravsan) + (frac_mud/diam_mud))

                  ! Bi : The portion of the coarse sediment class participating
                  !      in filling
          !!! Envisager de revoir formulation de Bi dans cas ou sable heterometrique, en faisant intervenir ecart type geometrique !!!
                  Bi = MIN((P2*Rn)/(n*Nc), Bmax_wu)

                  Term1 = (frac_gravsan/(1.0_rsh - poro_gravsan))*(1.0_rsh - Bi) ! Volume of the coarse size class without filling
                  Term2 = frac_gravsan*Bi                                    ! Volume of the coarse size class with filling
                  ! clamp away from 1 : poro_mud_kij can be re-derived as exactly
                  ! 1 at init/restart for some mud compositions, which would
                  ! otherwise divide Term3 by zero
                  Term3 = (frac_mud/(1.0_rsh - MIN(poro_mud_kij, 1.0_rsh - epsilon_mustang))) ! Volume of the fine size class

                  SumTerm = Term1 + Term2 + Term3
                  poro_kij = 1.0_rsh - (1.0_rsh/SumTerm)

               ELSE IF (poro_option .EQ. 3) THEN

                  ! modif plehir automn 2019
                  !crel_mud_kij=MIN( crel_mud_kij, ros(1)* ( (1.0_rsh-poro_gravsan)/poro_gravsan )* ( (1.0_rsh/frac_gravsan)-1.0_rsh ) )
                  !poro_kij = (ros(1)-crel_mud_kij)/(ros(1)+crel_mud_kij*((1.0_rsh/frac_mud) -1.0_rsh))
                  poro_kij = (ros(1) - crel_mud_kij)/(ros(1) + crel_mud_kij*((1.0_rsh/frac_mud) - 1.0_rsh))
                  ! clamp away from 1 : when frac_mud and crel_mud_kij are both
                  ! near-zero floating-point residues (not a consistent physical
                  ! trace-mud limit), this ratio can round to exactly 1 in double
                  ! precision, which otherwise divides by zero wherever poro_kij
                  ! is later used as 1/(1-poro_kij)
                  poro_kij = MIN(poro_kij, 1.0_rsh - epsilon_mustang)

               END IF

            ELSE

               ! modif plehir automn 2019
               ! faible fraction vaseuse, on reste en ideal coarse packing
               crel_mud_kij = ros(1)*((1.0_rsh - poro_gravsan)/poro_gravsan)*frac_mud/(1 - frac_mud)
               poro_kij = poro_gravsan - (1 - poro_gravsan)*frac_mud/(1 - frac_mud)
               ! poro_mud_kij=1.0_rsh/ros(1)
            END IF

         ELSE

            ! if mud only, poro=poro_mud
            IF (poro_option .EQ. 3) THEN
               poro_kij = MIN(1.0_rsh - (crel_mud_kij/ros(1)), 1.0_rsh - (cfreshmud/ros(1)))
            ELSE
               poro_kij = poro_mud_kij
            END IF

         END IF

      END IF ! poro_option .EQ. 1

      IF (poro_option .EQ. 3) poro_kij = MAX(poro_kij, poro_min)

      IF (poro_option .EQ. 3 .AND. poro_kij == 1.0_rsh) THEN
         print *, 'in mustang_comp_poro_mixsed poro=1'
         print *, '  > frac_gravsan=', frac_gravsan
         print *, '  > poro_gravsan=', poro_gravsan
         print *, '  > frac_mud=', frac_mud
         print *, '  > poro_mud_kij=', poro_mud_kij
         print *, '  > crel_mud_kij=', crel_mud_kij
         print *, '  > poro_icp=', poro_icp
         print *, '  > poro_ifp=', poro_ifp
         print *, '  > poro_kij=', poro_kij
      END IF

   END SUBROUTINE mustang_comp_poro_mixsed

  !!==============================================================================

   SUBROUTINE mustang_porosity(frac_sed, poro_mud_kij, crel_mud_kij, mass_tot, &
                               dzsa, ddzs, cvolgrv, mass_sed_nvpc, &
                               poro_kij, dzs_kij)

      !&E--------------------------------------------------------------------------
      !&E                 ***  SUBROUTINE mustang_porosity  ***
      !&E
      !&E ** Purpose : update porosity and thickness of a layer that is being
      !&E              partially eroded while its mixture persists (as opposed to
      !&E              a full reconfiguration event, e.g. a gravel lag after
      !&E              complete sand/mud winnowing, which calls
      !&E              mustang_comp_poro_mixsed directly instead - its existing
      !&E              poro_option=1 flat constant is already correct there)
      !&E
      !&E ** Description : poro_option=2/3 use the composition-dependent closure
      !&E              law (mustang_comp_poro_mixsed).
      !&E              poro_option=1 instead reinstates old V1's own formula for
      !&E              this case. This is what keeps poro_option=1 usable
      !&E              together with consolidation, as old V1 was.
      !&E
      !&E ** Called by :  sed_mustang_erosion_byclass, sed_mustang_erosion_mixture,
      !&E                 mustang_merge_surflayers, mustang_manage_small_mass_in_ksmax
      !&E
      !&E--------------------------------------------------------------------------
    !! * Arguments
      REAL(KIND=rsh), DIMENSION(1:imud2), INTENT(IN)    :: frac_sed
      REAL(KIND=rsh), INTENT(INOUT) :: poro_mud_kij
      REAL(KIND=rsh), INTENT(INOUT) :: crel_mud_kij
      REAL(KIND=rsh), INTENT(IN)    :: mass_tot, dzsa, ddzs, cvolgrv
      REAL(KIND=rsh), DIMENSION(1:nvpc), INTENT(IN)    :: mass_sed_nvpc
      REAL(KIND=rsh), INTENT(OUT)   :: poro_kij, dzs_kij
    !! * Local declarations
      INTEGER        :: iv
      REAL(KIND=rsh) :: cvolp

   !! * Executable part
      IF (poro_option .EQ. 1) THEN

         dzs_kij = MAX(dzsa - ddzs, dzsa*cvolgrv/cvolmaxsort)
         IF (dzs_kij .LE. 0.0_rsh) dzs_kij = epsilon_mustang

         cvolp = 0.0_rsh
         DO iv = 1, nvpc
            cvolp = cvolp + (mass_sed_nvpc(iv)/dzs_kij)/ros(iv)
         END DO
         poro_kij = 1.0_rsh - cvolp

      ELSE

         CALL mustang_comp_poro_mixsed(frac_sed, poro_mud_kij, crel_mud_kij, poro_kij)
         dzs_kij = mass_tot/((1.0_rsh - poro_kij)*ros(1))

      END IF

   END SUBROUTINE mustang_porosity

  !!==============================================================================

   SUBROUTINE mustang_eval_dissvar_IWSflux(i, j, k, code, phieau_ero_ij, &
                                           flx_s2w_eroij, porowater1, cv_sed1, &
                                           porowater2, cv_sed2, porowater_new)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_eval_dissvar_IWSflux  ***
      !&E
      !&E ** Purpose : Compute concentrations of dissolved variables in interstitial waters
      !&E              with water fluxes and variables fluxes at the interface
      !&E
      !&E ** Description : 0D
      !&E                variables IN :  k,code,porowater1,cv_sed1,
      !&E                                            porowater2,cv_sed2,
      !&E                                            porowater_new
      !&E                variables OUT : cv_sed, flx_s2w,flx_w2s,phieau_s2w
      !&E
      !&E  ATTENTION : MF is not taking into account -
      !&E              morphodynamic with MF different to 1 is not compatible with dissolved variables and interstitial water
      !&E
      !&E ** Called by :  sed_erosion,..
      !&E
      !&E--------------------------------------------------------------------------
   !! * Arguments
      INTEGER, INTENT(IN)                                         :: i, j, k, code
      REAL(KIND=rsh), INTENT(INOUT), OPTIONAL                     :: phieau_ero_ij
      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(INOUT), OPTIONAL:: flx_s2w_eroij
      REAL(KIND=rsh), INTENT(IN), OPTIONAL                        :: porowater1, porowater2, porowater_new
      REAL(KIND=rsh), DIMENSION(-1:nv_adv), INTENT(IN), OPTIONAL   :: cv_sed1, cv_sed2

   !! * Local declarations
      INTEGER        ::  iv
      REAL(KIND=rsh) :: dporow
   !!---------------------------------------------------------------------------
   !! * Executable part

      IF (code == 1) THEN
     !! case where suppression of layer k
         IF (l_diss_insed) THEN
            flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) + &
                                            cv_sed1(nvp + 1:nv_adv)*porowater1
            flx_s2w_eroij(-1:0) = flx_s2w_eroij(-1:0) + &
                                  cv_sed1(-1:0)*porowater1
         END IF
         IF (l_fluxwat_IWS) THEN
            phieau_ero_ij = phieau_ero_ij + REAL(porowater1*surf_cell(i, j), rlg)
         END IF

      ELSE IF (code == 2) THEN
      !! case where 2 layers are melted (no fluxes) (not at surface or in the case of active layer)
         IF (l_diss_insed) THEN
            cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 + &
                                               cv_sed2(nvp + 1:nv_adv)*porowater2) &
                                              /porowater_new
            cv_sed(-1:0, k, i, j) = (cv_sed1(-1:0)*porowater1 + cv_sed2(-1:0)*porowater2) &
                                    /porowater_new
         END IF

      ELSE IF (code == 3) THEN
      !! case where a part of the surface layer is eroded
         dporow = porowater1 - porowater_new
         IF (dporow > 0.0_rsh) THEN
            ! output of porewater in sediment

            IF (l_diss_insed) THEN
               flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) + &
                                               cv_sed1(nvp + 1:nv_adv)*dporow
               flx_s2w_eroij(-1:0) = flx_s2w_eroij(-1:0) + cv_sed1(-1:0)*dporow
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_ero_ij = phieau_ero_ij + REAL(dporow*surf_cell(i, j), rlg)
            END IF
         ELSE
            ! input of porewater in sediment dporow <0
            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 &
                                                  - cw_bottom_mustang(nvp + 1:nv_adv, i, j)*dporow)/porowater_new
               flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) + dporow*cw_bottom_mustang(nvp + 1:nv_adv, i, j)

               cv_sed(-1, k, i, j) = (cv_sed1(-1)*porowater1 &
                                      - temp_bottom_mustang(i, j)*dporow)/porowater_new
               cv_sed(0, k, i, j) = (cv_sed1(0)*porowater1 &
                                     - sal_bottom_mustang(i, j)*dporow)/porowater_new
               flx_s2w_eroij(-1) = flx_s2w_eroij(-1) + temp_bottom_mustang(i, j)*dporow
               flx_s2w_eroij(0) = flx_s2w_eroij(0) + sal_bottom_mustang(i, j)*dporow
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_ero_ij = phieau_ero_ij + REAL(dporow*surf_cell(i, j), rlg)
            END IF
         END IF

      ELSE IF (code == 4) THEN
      !! case where 2 layers are melted in the case of active layer formation
         IF (l_diss_insed) THEN
            cv_sed(nvp + 1:nv_adv, k, i, j) = cw_bottom_mustang(nvp + 1:nv_adv, i, j)
            flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) + &
                                            cv_sed1(nvp + 1:nv_adv)*porowater1 + cv_sed2(nvp + 1:nv_adv)*porowater2 &
                                            - cw_bottom_mustang(nvp + 1:nv_adv, i, j)*porowater_new
            cv_sed(0, k, i, j) = sal_bottom_mustang(i, j)
            cv_sed(-1, k, i, j) = temp_bottom_mustang(i, j)
            flx_s2w_eroij(0) = flx_s2w_eroij(0) + cv_sed1(0)*porowater1 + cv_sed2(0)*porowater2 &
                               - sal_bottom_mustang(i, j)*porowater_new
            flx_s2w_eroij(-1) = flx_s2w_eroij(-1) + cv_sed1(-1)*porowater1 + cv_sed2(-1)*porowater2 &
                                - temp_bottom_mustang(i, j)*porowater_new
         END IF
         IF (l_fluxwat_IWS) THEN
            !phieau_s2w(i,j)=phieau_s2w(i,j)+REAL((porowater1+porowater2-porowater_new)*surf_cell(i,j),rlg)
            phieau_ero_ij = phieau_ero_ij + REAL((porowater1 + porowater2 - porowater_new)*surf_cell(i, j), rlg)
         END IF

      ELSE IF (code == 5) THEN
      !! case where there is a deposit and the surface layer is increased
         dporow = porowater_new - porowater1
         IF (dporow > 0.0_rsh) THEN
            ! input of porewater in sediment

            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 &
                                                  + cw_bottom_mustang(nvp + 1:nv_adv, i, j)*dporow)/porowater_new
               flx_w2s(nvp + 1:nv_adv, i, j) = flx_w2s(nvp + 1:nv_adv, i, j) + dporow*cw_bottom_mustang(nvp + 1:nv_adv, i, j)
               cv_sed(0, k, i, j) = (porowater1*cv_sed1(0) + dporow*sal_bottom_mustang(i, j))/porowater_new
               flx_w2s(0, i, j) = flx_w2s(0, i, j) + dporow*sal_bottom_mustang(i, j)
               cv_sed(-1, k, i, j) = (porowater1*cv_sed1(-1) + dporow*temp_bottom_mustang(i, j))/porowater_new
               flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + dporow*temp_bottom_mustang(i, j)
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) - REAL(dporow*surf_cell(i, j), rlg)
            END IF

         ELSE
            ! output of porewater in sediment (cv_sed unchanged)

            IF (l_diss_insed) THEN
               flx_w2s(nvp + 1:nv_adv, i, j) = flx_w2s(nvp + 1:nv_adv, i, j) + dporow*cw_bottom_mustang(nvp + 1:nv_adv, i, j)
               flx_w2s(0, i, j) = flx_w2s(0, i, j) + dporow*sal_bottom_mustang(i, j)
               flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + dporow*temp_bottom_mustang(i, j)
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) - REAL(dporow*surf_cell(i, j), rlg)
            END IF
         END IF

      ELSE IF (code == 6) THEN
      !! case where there is a deposit and a new surface layer is created
      !! l_increase_dep=False
         IF (l_diss_insed) THEN
            cv_sed(nvp + 1:nv_adv, k, i, j) = cw_bottom_mustang(nvp + 1:nv_adv, i, j)
            flx_w2s(nvp + 1:nv_adv, i, j) = flx_w2s(nvp + 1:nv_adv, i, j) + &
                                            cw_bottom_mustang(nvp + 1:nv_adv, i, j)*porowater_new
            cv_sed(0, k, i, j) = sal_bottom_mustang(i, j)
            cv_sed(-1, k, i, j) = temp_bottom_mustang(i, j)
            flx_w2s(0, i, j) = flx_w2s(0, i, j) + sal_bottom_mustang(i, j)*porowater_new
            flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + temp_bottom_mustang(i, j)*porowater_new
         END IF
         IF (l_fluxwat_IWS) THEN
            phieau_s2w(i, j) = phieau_s2w(i, j) - REAL(porowater_new*surf_cell(i, j), rlg)
         END IF

      ELSE IF (code == 7) THEN
      !! case where there is a deposit and a new surface layer is created
      !!l_icrease_dep=true
         !
         ! water quantity in the new layer coming from deposit  (porowater2)
         dporow = porowater1 + porowater2 - porowater_new
         IF (dporow > 0.0_rsh) THEN
            ! output of porewater from sediment to water

            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 &
                                                  + cw_bottom_mustang(nvp + 1:nv_adv, i, j)*porowater2)/(porowater_new + dporow)
               flx_w2s(nvp + 1:nv_adv, i, j) = flx_w2s(nvp + 1:nv_adv, i, j) - cv_sed(nvp + 1:nv_adv, k, i, j)*dporow
               cv_sed(0, k, i, j) = (porowater1*cv_sed1(0) + porowater2*sal_bottom_mustang(i, j))/(porowater_new + dporow)
               flx_w2s(0, i, j) = flx_w2s(0, i, j) - cv_sed(0, k, i, j)*dporow
               cv_sed(-1, k, i, j) = (porowater1*cv_sed1(-1) + porowater2*temp_bottom_mustang(i, j))/(porowater_new + dporow)
               flx_w2s(-1, i, j) = flx_w2s(-1, i, j) + -cv_sed(-1, k, i, j)*dporow
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) + REAL(dporow*surf_cell(i, j), rlg)
            END IF

         ELSE
            ! input of porewater in sediment  dporow <0
            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 + &
                                                  cw_bottom_mustang(nvp + 1:nv_adv, i, j)*(porowater2 - dporow))/porowater_new
               flx_w2s(nvp + 1:nv_adv, i, j) = flx_w2s(nvp + 1:nv_adv, i, j) &
                                               - cw_bottom_mustang(nvp + 1:nv_adv, i, j)*(porowater2 - dporow)
               cv_sed(-1, k, i, j) = (cv_sed1(-1)*porowater1 + &
                                      temp_bottom_mustang(i, j)*(porowater2 - dporow))/porowater_new
               cv_sed(0, k, i, j) = (cv_sed1(0)*porowater1 &
                                     - sal_bottom_mustang(i, j)*(porowater2 - dporow))/porowater_new
               flx_w2s(-1, i, j) = flx_w2s(-1, i, j) - temp_bottom_mustang(i, j)*(porowater2 - dporow)
               flx_w2s(0, i, j) = flx_w2s(0, i, j) - sal_bottom_mustang(i, j)*(porowater2 - dporow)
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_s2w(i, j) = phieau_s2w(i, j) + REAL((porowater2 - dporow)*surf_cell(i, j), rlg)
            END IF
         END IF

      ELSE IF (code == 8) THEN
      !! case where 2 layers are melted at surface but not in the case of active layer
         dporow = porowater1 + porowater2 - porowater_new
         IF (dporow > 0.0_rsh) THEN
            ! output of porewater in sediment

            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 + &
                                                  cv_sed2(nvp + 1:nv_adv)*porowater2) &
                                                 /(porowater_new + dporow)
               flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) + &
                                               cv_sed(nvp + 1:nv_adv, k, i, j)*dporow
               cv_sed(-1:0, k, i, j) = (cv_sed1(-1:0)*porowater1 + &
                                        cv_sed2(-1:0)*porowater2) &
                                       /(porowater_new + dporow)
               flx_s2w_eroij(-1:0) = flx_s2w_eroij(-1:0) + cv_sed(-1:0, k, i, j)*dporow
            END IF
            IF (l_fluxwat_IWS) THEN
               phieau_ero_ij = phieau_ero_ij + REAL(dporow*surf_cell(i, j), rlg)
            END IF
         ELSE
            ! input of porewater in sediment  dporow <0
            IF (l_diss_insed) THEN
               cv_sed(nvp + 1:nv_adv, k, i, j) = (cv_sed1(nvp + 1:nv_adv)*porowater1 + &
                                                  cv_sed2(nvp + 1:nv_adv)*porowater2 &
                                                  - cw_bottom_mustang(nvp + 1:nv_adv, i, j)*dporow)/porowater_new
               flx_s2w_eroij(nvp + 1:nv_adv) = flx_s2w_eroij(nvp + 1:nv_adv) - dporow*cw_bottom_mustang(nvp + 1:nv_adv, i, j)

               cv_sed(-1, k, i, j) = (cv_sed1(-1)*porowater1 + cv_sed2(-1)*porowater2 &
                                      - temp_bottom_mustang(i, j)*dporow)/porowater_new
               cv_sed(0, k, i, j) = (cv_sed1(0)*porowater1 + cv_sed2(0)*porowater2 &
                                     - sal_bottom_mustang(i, j)*dporow)/porowater_new
               flx_s2w_eroij(-1) = flx_s2w_eroij(-1) + temp_bottom_mustang(i, j)*dporow
               flx_s2w_eroij(0) = flx_s2w_eroij(0) + sal_bottom_mustang(i, j)*dporow
            END IF
            IF (l_fluxwat_IWS) THEN
               !phieau_s2w(i,j)=phieau_s2w(i,j)+REAL(dporow*surf_cell(i,j),rlg)
               phieau_ero_ij = phieau_ero_ij + REAL(dporow*surf_cell(i, j), rlg)
            END IF
         END IF

      END IF

   END SUBROUTINE mustang_eval_dissvar_IWSflux

  !!==============================================================================
   SUBROUTINE mustang_eval_bedload(i, j, ksmax, flx_bxij, flx_byij)

      !&E--------------------------------------------------------------------------
      !&E                 ***  ROUTINE mustang_eval_bedload  ***
      !&E
      !&E ** Purpose : Compute bedload transport from the formulation of Wu and Lin (2014)
      !&E              with hinding/exposure processes
      !&E
      !&E ** Description : 0D
      !&E                variables IN :  ksmax,om_r,on_r, ibedload1,ibedload2
      !&E                              diam_sed,cv_sed,c_sedtot,roswat_bot
      !&E                              stresscri0, tauskin,ros,raphbx,raphby,
      !&E                              tauskin_c_u,tauskin_c_v,
      !&E                              l_peph_bedload,l_slope_effect_bedload
      !&E                variables OUT : flx_bx,flx_by
      !&E
      !&E ** Note : pi and g must be known
      !&E
      !&E ** Called by :  sed_erosion
      !&E
      !&E--------------------------------------------------------------------------

   !! * Modules used
# if defined WAVE_OFFLINE || defined MRL_WCI || defined OW_COUPLING
      USE mustang_vandera, ONLY: vandera_qbw
      USE mustang_croco, ONLY: wave_height, wave_period, wave_direction
# endif

   !! * Arguments
      INTEGER, INTENT(IN)                                      :: i, j, ksmax
      REAL(KIND=rsh), DIMENSION(1:nvp), INTENT(out)             :: flx_bxij, flx_byij

   !! * Local declarations
      INTEGER        ::  iv, jiv
      REAL(KIND=rsh) ::  ph, pe, pephm_fcor
      REAL(KIND=rsh) ::  phi_bed, qb
      REAL(KIND=rsh) ::  dhdx, dhdy, betas, betan, alphas, alphan, flx_bxij_star, flx_byij_star
      REAL(KIND=rsh) ::  qbw_x, qbw_y
# if defined WAVE_OFFLINE || defined MRL_WCI || defined OW_COUPLING
      REAL(KIND=rsh), DIMENSION(i:i, j:j) :: Hs_vandera, Td_vandera, Dw_vandera
# endif
      REAL(KIND=rsh), DIMENSION(nvpc) :: toce_loc
      REAL(KIND=rsh), PARAMETER :: m = 0.6_rsh ! for hinding / exposure processes
      REAL(KIND=rsh), PARAMETER :: tand30 = 0.577350269189626  ! TAND(30.0_rsh)=TAN(30*pi/180)=TAN(0.523599)
   !!---------------------------------------------------------------------------
   !! * Executable part

      !nu=0.00000136_rsh !a utiliser si capacite de transport pour suspension

      ! Bedload Flux  calculated in center of the mesh i,j (will intervene in the computation of "mass_out")
      ! see Rivier et al. (2017) Coastal Dynamics)
      flx_bxij(:) = 0.0_rsh
      flx_byij(:) = 0.0_rsh
      ! Critical shear stress for each class based on masking / exposure processes
      toce_loc(:) = 0.0_rsh
      ! Vandera - wave skewness and asymmetry effect
      qbw_x = 0.0_rsh
      qbw_y = 0.0_rsh
# if defined WAVE_OFFLINE || defined MRL_WCI || defined OW_COUPLING
      IF (l_vandera) THEN
         Hs_vandera = wave_height(i, i, j, j)
         Td_vandera = wave_period(i, i, j, j)
         Dw_vandera = wave_direction(i, i, j, j)
      END IF
# endif

      DO iv = ibedload1, ibedload2

     !!! Critical shear stress toce_loc in N/m2
         IF (l_peph_bedload) THEN
            ph = 0.0_rsh
            pe = 0.0_rsh
            ! Hindering / exposure coefficients for sediment class iv, ph and pe, respectively
            DO jiv = 1, isand2 ! imud2 ou isand2 --> reflechir --> preference pour isand2
               ph = ph + (diam_sed(jiv)/(diam_sed(jiv) + diam_sed(iv))) &
                    *(max(0.0_rsh, cv_sed(jiv, ksmax, i, j))/(max(epsilon_mustang, c_sedtot(ksmax, i, j))))
               pe = pe + (diam_sed(iv)/(diam_sed(jiv) + diam_sed(iv))) &
                    *(max(0.0_rsh, cv_sed(jiv, ksmax, i, j))/(max(epsilon_mustang, c_sedtot(ksmax, i, j))))
            END DO
            pephm_fcor = (pe/ph)**(-m)

            IF (l_outsed_pephm_fcor) var2D_pephm_fcor(iv, i, j) = pephm_fcor

            toce_loc(iv) = stresscri0(iv)*pephm_fcor
            !IF ((ph .LT. 0.0_rsh) .OR. (pe.LT. 0.0_rsh) .OR. (ph .GT. 1.0_rsh) .OR. (pe .GT. 1.0_rsh)) &
            ! write(*,*) 'peph', i,j,pe, ph
         ELSE
            toce_loc(iv) = stresscri0(iv)
         END IF

# if defined key_ANA_bedload
         phi_bed = 0.001*ubar(i, j, knew)**3.0_rsh
         qb = phi_bed & !  m2/s
              *ros(iv)*cv_sed(iv, ksmax, i, j)/(c_sedtot(ksmax, i, j) + epsilon_mustang) ! kg/m/s
# else
         phi_bed = 0.0053_rsh*(max((tauskin(i, j)/toce_loc(iv)) - 1.0_rsh, 0.0_rsh))**2.2_rsh

         ! Calculation of the rate of transport by bedload for class iv.
         ! We multiply by ros (iv) so we choose to have qb in kg/m/ s and not in m2/s
         qb = phi_bed*sqrt((ros(iv)/rho0 - 1.0_rsh)*g*diam_sed(iv)**3.0_rsh) &
              *ros(iv)*cv_sed(iv, ksmax, i, j)/(c_sedtot(ksmax, i, j) + epsilon_mustang) ! kg/m/s
# endif
         !qb_ini(iv,i,j)=qb !pour ecriture en sortie

         !============Projection sur x et y en fonction de la direction de la tension sur le fond ==============

         flx_bxij(iv) = qb*tauskin_x(i, j)/(tauskin_c(i, j) + epsilon_mustang)
         flx_byij(iv) = qb*tauskin_y(i, j)/(tauskin_c(i, j) + epsilon_mustang)

         IF (l_slope_effect_bedload) THEN

            !============Accounting for slope effects in computations of bedload fluxes============

            ! parametres Lesser : alphabs and alphabn are defined in paramustang.txt
            !============Preparation parametres Lesser===
            IF (htot(i + 1, j) .GT. h0fond .AND. htot(i - 1, j) .GT. h0fond) THEN
               dhdx = slope_dhdx(i, j)
            ELSE
               dhdx = 0.0_rsh
            END IF
            IF (htot(i, j + 1) .GT. h0fond .AND. htot(i, j - 1) .GT. h0fond) THEN
               dhdy = slope_dhdy(i, j)
            ELSE
               dhdy = 0.0_rsh
            END IF
            betas = MIN(ATAN(dhdx*flx_bxij(iv)/(qb + epsilon_mustang) &
                             + dhdy*flx_byij(iv)/(qb + epsilon_mustang)) &
                        , 0.9_rsh*30.0_rsh/180.0_rsh*pi)
            betan = ATAN(-dhdx*flx_byij(iv)/(qb + epsilon_mustang) + dhdy*flx_bxij(iv)/(qb + epsilon_mustang))

            alphas = 1.0_rsh + alphabs*(tand30/(COS(betas)*(tand30 - TAN(betas)) + epsilon_mustang) - 1)
            alphan = alphabn*(toce_loc(iv)/(tauskin(i, j) + epsilon_mustang))**0.5_rsh*TAN(betan)

            !============Application Lesser==============
            flx_bxij_star = alphas*flx_bxij(iv)
            flx_byij_star = alphas*flx_byij(iv)

            flx_bxij(iv) = flx_bxij_star - alphan*flx_byij_star
            flx_byij(iv) = flx_byij_star + alphan*flx_bxij_star

           !!==============================================================================
         END IF

# if defined WAVE_OFFLINE || defined MRL_WCI || defined OW_COUPLING
         IF (l_vandera) THEN
            CALL vandera_qbw(htot(i, j), Hs_vandera(i, j), Td_vandera(i, j), Dw_vandera(i, j), &
                             ros(iv), diam_sed(iv), qbw_x, qbw_y)
            ! qbw_x, qbw_y in kg/m/s
            flx_bxij(iv) = flx_bxij(iv) + qbw_x
            flx_byij(iv) = flx_byij(iv) + qbw_y
         END IF
# endif

         ! sedimask_h0plusxe : = 1 si h+ssh .GT. 1    = 0 sinon
         ! ==> Le flux charrie en X et Y est mis a 0 si la maille voisine est a terre
         !TODO : put this in subroutine in mustang_croco because it is host dependant (raphbx&raphby)

         flx_bxij(iv) = (flx_bxij(iv) + abs(flx_bxij(iv)))*0.5_rsh*raphbx(i + 1, j)*sedimask_h0plusxe(i + 1, j) + &
                        (flx_bxij(iv) - abs(flx_bxij(iv)))*0.5_rsh*raphbx(i, j)*sedimask_h0plusxe(i - 1, j)

         flx_byij(iv) = (flx_byij(iv) + abs(flx_byij(iv)))*0.5_rsh*raphby(i, j + 1)*sedimask_h0plusxe(i, j + 1) + &
                        (flx_byij(iv) - abs(flx_byij(iv)))*0.5_rsh*raphby(i, j)*sedimask_h0plusxe(i, j - 1)

         ! Morphological factor

         flx_bxij(iv) = MF*flx_bxij(iv)
         flx_byij(iv) = MF*flx_byij(iv)

         ! flx_bx_int and flx_by_int
         IF (l_outsed_bedload) THEN
            var2D_flx_bx_int(i, j) = var2D_flx_bx_int(i, j) + flx_bxij(iv) !pour ecriture en sortie
            var2D_flx_by_int(i, j) = var2D_flx_by_int(i, j) + flx_byij(iv) !pour ecriture en sortie
         END IF

         ! So we have at the output the bedload fluxes coming out of the mesh i,j en kg/m/s

      END DO

   END SUBROUTINE mustang_eval_bedload

!!===========================================================================
   pure real function mustang_E0sand(diamsan, taucr, rossan, ws_sand)
!&E--------------------------------------------------------------------------
!&E                 *** FUNCTION mustang_E0sand  ***
!&E Compute the sand erosion constant in kg.m-2.s-1 given e0_sand_option.
!&E * If e0_sand_option = 0 : use of  e0_sand read in namelist
!&E * If e0_sand_option = 1 : sand erosion constant computed from Van Rijn (1984)
!&E                           formulation
!&E * If e0_sand_option = 2 : sand erosion constant computed by an erodimetry
!&E                           formulation (function of mean sand diameter)
!&E * If e0_sand_option = 3 : sand erosion constant computed in order to use a
!&E                           pick-up function for the erosion fluxe. The volumetric
!&E                           concentration at reference level aref is from
!&E                           Wu and Lin (2014) eq.34.
!&E--------------------------------------------------------------------------
      implicit none
      real, intent(in) :: diamsan ! sediment diameter (m)
      real, intent(in) :: taucr   ! critical shear stress (N.m-2)
      real, intent(in) :: rossan  ! sediment density (kg/m3)
      real, intent(in) :: ws_sand ! sediment settling velocity (m/s)
! SOURCE
      real             :: diamsan_star, ws_diamsan

      if (E0_sand_option == 0) then
         ! use of E0_sand read in namelist (E0_sand_para read in paramustang)
         mustang_E0sand = E0_sand_Cst
      elseif (E0_sand_option == 1 .and. rossan .gt. 1000_rsh) then
         ! E0_sand computed from Van Rijn (1984) formulation
         mustang_E0sand = 0.00033_rsh*rossan*((rossan/1000.0_rsh - 1.0_rsh)*9.81*diamsan)**0.5_rsh &
                          *(diamsan*((rossan/1000.0_rsh - 1)*9.81_rsh/(0.000001_rsh)**2)**(1.0_rsh/3.0_rsh))**(0.3_rsh)
      elseif (E0_sand_option == 2) then
         ! E0_sand computed by an erodimetry formulation (function of mean sand diameter)
         mustang_E0sand = taucr**n_eros_sand*min(0.27, 1000.*diamsan - 0.01)
      elseif (E0_sand_option == 3) then
         ! E0_sand computed from WU and Lin (2014) concentration at reference level and Van Rijn pick-up function
         mustang_E0sand = ws_sand*rossan*0.0032*diamsan/aref_sand
      end if

      mustang_E0sand = E0_sand_para*mustang_E0sand

   end function ! mustang_E0sand

!!==============================================================================
   FUNCTION isitcohesive(cvsed_sup_i_j, criterion_cohesive)
      !&E--------------------------------------------------------------------------
      !&E                 *** FUNCTION isitcohesive  ***
      !&E      returns true if the superficial sediment is cohesive, false otherwise
      !&E--------------------------------------------------------------------------

      LOGICAL :: isitcohesive
      REAL(KIND=rsh), DIMENSION(-1:nv_tot):: cvsed_sup_i_j
      REAL(KIND=rsh) :: sommud, somsan, somgrav, criterion_cohesive
      INTEGER :: iv
      REAL(KIND=rsh), PARAMETER  ::  epsilon_isit = 0.000000001_rsh

      sommud = 0.0_rsh
      somsan = 0.0_rsh
      somgrav = 0.0_rsh

      DO iv = imud1, imud2
         sommud = sommud + cvsed_sup_i_j(iv)
      END DO
      DO iv = isand1, isand2
         somsan = somsan + cvsed_sup_i_j(iv)
      END DO
      DO iv = igrav1, igrav2
         somgrav = somgrav + cvsed_sup_i_j(iv)
      END DO

      IF (sommud/(sommud + somsan + somgrav + epsilon_isit) .GE. criterion_cohesive) THEN
         isitcohesive = .TRUE.
      ELSE
         isitcohesive = .FALSE.
      END IF

   END FUNCTION isitcohesive
!!==============================================================================
#endif  /* end if define MUSTANG */

END MODULE mustang_core

