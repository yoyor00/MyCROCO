! Copyright (C) 2022-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_SUBSTANCE_MUSTANG.txt

#include "cppdefs.h"
!----------------------------------------------------------------------------
MODULE mustang_coupler
!----------------------------------------------------------------------------

#if defined MUSTANG

!&E==========================================================================
!&E                   ***  MODULE  mustang_coupler  ***
!&E
!&E ** Purpose : concerns coupling MUSTANG with hydro code
!&E
!&E ** Description :
!&E   subroutine coupl_conv2MUSTANG ! calculation of some variables needed
!&E                                   by MUSTANG
!&E   subroutine coupl_MUSTANG2hydro ! transfert from MUSTANG to hydro code
!&E
!&E==========================================================================

   USE mustang_com
   USE substance_com
   USE substance_hydro_interface
   USE croco_namelist, ONLY: rho0

   IMPLICIT NONE

   ! functions & routines of this module, called outside :
   PUBLIC coupl_conv2MUSTANG, coupl_MUSTANG2hydro

   PRIVATE

CONTAINS
    !!=======================================================================
   SUBROUTINE coupl_conv2MUSTANG(ifirst, ilast, jfirst, jlast, iappel, &
                                 WATER_CONCENTRATION)
      !&E----------------------------------------------------------------------
      !&E                 ***  ROUTINE coupl_conv2MUSTANG  ***
      !&E
      !&E ** Purpose : transfer cv_Wat and htot et alt_cw1 computation
      !&E               only inside the domain, not at boundaries meshes
      !&E
      !&E ** Description :
      !&E  arguments IN : WATER_CONCENTRATION
      !&E  arguments OUT: no (all variables  in mustang_com)
      !&E
      !&E   variables OUT :
      !&E       htot (total water height )
      !&E       epn_bottom (thickness of water the bottom layer)
      !&E       sal_bottom_MUSTANG,temp_bottom_MUSTANG (salinity, temperature
      !&E           in the water bottom layer)
      !&E       cw_bottom_MUSTANG ( concentrations in the water bottom layer)
      !&E       roswat_bot ( water density  in the water bottom layer)
      !&E
      !&E   initial call  (iappel=0 for initialization):
      !&E       extraction of thickness, salinity, temperature and water
      !&E           concentrations and densities in the bottom of the water
      !&E           column
      !&E
      !&E   first call (iappel=1) :
      !&E       extraction of thickness, salinity, temperature and water
      !&E           concentrations and densities in the bottom of the water
      !&E           column
      !&E       calculation of total water height
      !&E       calculation of  alt_cw1  : altitude of the computation point
      !&E           of Cw in the  bottom layer
      !&E
      !&E   second call (iappel=2) :
      !&E       extraction of thickness, salinity, temperature and water
      !&E           concentrations and densities in the bottom of the water
      !&E           column
      !&E       calculation of total water height
      !&E       if not MARS : conversion to transmit to MUSTANG the hydro
      !&E           variables: flx_w2s_sum_CROCO: effective deposit flux
      !&E           of the particle variables during transport
      !&E
      !&E ** Called by :  MUSTANG_init (iappel=0)
      !&E                 sed_MUSTANG_update (iappel=1)
      !&E                 sed_MUSTANG_deposition (iappel=2)
      !&E
      !&E----------------------------------------------------------------------

   !! * Arguments
      INTEGER, INTENT(IN)  :: ifirst, ilast, jfirst, jlast, iappel
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, N, 3, NT), INTENT(IN) :: WATER_CONCENTRATION
   !! * Local declarations
      INTEGER  :: iv, i, j, niter

   !! * Executable part
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            ! WARNING : not need to calculate at boundaries meshes where MUSTANG is not applied

            ! extraction of  concentrations in the bottom of the water column
           !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! CROCO vecteur au temps 1, 2 ou 3 ????
! iappel 1 : before mixing, index has to be nstp
! iappel 2 : after mixing, index has to be nnew
            IF (iappel .eq. 1) THEN
               niter = nstp
            ELSE IF (iappel .eq. 2) THEN
               niter = nnew
            ELSE
               niter = 1
            END IF
# ifdef SALINITY
            sal_bottom_MUSTANG(i, j) = WATER_CONCENTRATION(i, j, 1, niter, itemp + 1)
# else
            sal_bottom_MUSTANG(i, j) = 35.
# endif
# ifdef TEMPERATURE
            temp_bottom_MUSTANG(i, j) = WATER_CONCENTRATION(i, j, 1, niter, itemp)
# else
            temp_bottom_MUSTANG(i, j) = 15.
# endif
            cw_bottom_MUSTANG(1:nv_adv, i, j) = WATER_CONCENTRATION(i, j, 1, niter, itsubs1:itsubs2)

            ! thickness of the bottom water layer or altitude at the top of the bottom layer
            ! + water density in the bottom water layer
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! CROCO z_w connu via scalars.h
            epn_bottom_MUSTANG(i, j) = z_w(i, j, 1) - z_w(i, j, 0)
            roswat_bot(i, j) = rho(i, j, 1) + rho0

         END DO
      END DO

      IF (iappel > 0) THEN
         ! WARNING : need to calculate htot at all meshes (imin+1:imax, jmin+1: jmax)
         ! at interior meshes : for ljmin-1 and ljmax+1
         DO j = jfirst - 1, jlast + 1
            DO i = ifirst - 1, ilast + 1
               !  htot : total water height
               htot(i, j) = z_w(i, j, N) + h(i, j)
            END DO
         END DO

      END IF
      IF (iappel == 1) THEN
         ! first call before evaluation of settling velocities, erosion, consolidation, diffusion

         DO j = jfirst, jlast
            DO i = ifirst, ilast
               ! alt_cw1 : altitude of the computation point of Cw in the  bottom layer
               ! could be eliminated if the concentration calculation point is always in the middle of the layer
               ! but if not true, you have to calculate this altitude differently
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
               alt_cw1(i, j) = z_r(i, j, 1) - z_w(i, j, 0)
            END DO
         END DO

      ELSE IF (iappel == 2) THEN

         ! second call before evaluation of sediment deposition :  cumulated settling flux

         DO j = jfirst, jlast
            DO i = ifirst, ilast
               DO iv = -1, nv_adv
                  flx_w2s_sum(iv, i, j) = flx_w2s_sum_CROCO(i, j, itsubs1 + iv - 1) ! flux de depot cumule effectif apres transport
               END DO
            END DO
         END DO

      END IF

   END SUBROUTINE coupl_conv2MUSTANG
!!===========================================================================
   SUBROUTINE coupl_MUSTANG2hydro(ifirst, ilast, jfirst, jlast)
      !&E----------------------------------------------------------------------
      !&E                 ***  ROUTINE coupl_MUSTANG2flx ***
      !&E
      !&E ** Purpose : transfer flx_w2s , ws3 ,flx_s2w for hydro code
      !&E
      !&E ** Description : conversion for hydro code
      !&E  arguments OUT: no because stored in mustang_com
      !&E     flx_w2s_CROCO : deposit trends
      !&E     flx_s2w_CROCO : erosion flux
      !&E     EROS_FLUX_TEMP_s2w et eros_flix_SAL : erosion flux for
      !&E                                           temperature, salinity
      !&E
      !&E ** Called by :  sed_MUSTANG_update
      !&E
      !&E----------------------------------------------------------------------
    !! * Arguments
      INTEGER, INTENT(IN) :: ifirst, ilast, jfirst, jlast
    !! * Local declarations
      INTEGER :: iv, i, j

    !! * Executable part
      ! exchange erosion  fluxes
      DO j = jfirst, jlast
         DO i = ifirst, ilast
            DO iv = 1, nvp
               flx_w2s_CROCO(i, j, itsubs1 + iv - 1) = flx_w2s(iv, i, j)
            END DO
            DO iv = 1, nv_adv
               flx_s2w_CROCO(i, j, itsubs1 + iv - 1) = flx_s2w(iv, i, j)
            END DO
            ! temperature
            flx_s2w_CROCO(i, j, itemp) = flx_s2w(-1, i, j)
            ! salinity
            flx_s2w_CROCO(i, j, itemp + 1) = flx_s2w(0, i, j)
            ! no transfer of flx_w2s_CROCO_TEMP et SAL and for dissolved subst.
            ! because they are merged in flx_s2w_CROCO for dissolved variables
            ! (flx_s2w_CROCO=erosion-settling+consolidation-diffusion)
         END DO
      END DO

   END SUBROUTINE coupl_MUSTANG2hydro
!!===========================================================================
#endif /* ifdef MUSTANG */

END MODULE mustang_coupler
