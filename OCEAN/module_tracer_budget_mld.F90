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
      module module_tracer_budget_mld
!============================================================================
!!                   ***  MODULE  module_tracer_budget_mld  ***
!!
!! This module manages tracer budget averaged over MLD
!============================================================================
#include "cppdefs.h" 

# if defined DIAGNOSTICS_TS_MLD

#  ifdef MASKING
#   define SWITCH *
#  else
#   define SWITCH !
#  endif
      use param
      use scalars, only: nstp,nnew
      use module_mld, only: idx_mld_density, &
                         idx_mld_temperature, &
                         idx_mld_turbulence
      use croco_namelist, only: mld_crit_type, &
              mld_crit_dens, mld_crit_temp, &
              mld_crit_turb, mld_depth_ref_turb, &
              mld_depth_ref_dens, mld_depth_ref_temp
      use croco_namelist, only: dt

      implicit none
 
      private 
 
      public :: get_diagTS_over_mld

#include "diagnostics.h"
#include "grid.h"
#include "ocean3d.h"
#include "mixing.h"

      contains
!==========================================================================
!==========================================================================
       subroutine get_diagTS_over_mld(Istr,Iend,Jstr,Jend, &
                  itrc,T_mld_nnew,T_mld_nstp,mode)
!--------------------------------------------------------------------------
! Purposes : main routine to get TS diagnostics integrated over MLD
!            3 steps : (1) get mld and vertical index of mld
!                      (2) compute the integral of TS diagnostics over MLD
!                      (3) compute rate and entrainement/detrainement terms
!
! Called by : step3d_t.F, t3dmix_ISO.F, t3dmix_S.F, t3dmix_spg.F
!--------------------------------------------------------------------------

        ! Arguments
        integer, intent(in) :: Istr,Iend,Jstr,Jend,itrc
        integer, intent(in) :: mode
        real, intent(inout) :: T_mld_nnew(PRIVATE_2D_SCRATCH_ARRAY), &
                T_mld_nstp(PRIVATE_2D_SCRATCH_ARRAY)

        ! Local declarations
        integer :: mode_step3d=1
        integer :: mode_t3dmix_S=2
        integer :: mode_t3dmix_ISO=3
        integer :: mode_t3dmix_spg=4
        integer :: kmld_integ(PRIVATE_2D_SCRATCH_ARRAY)
        integer :: kmld_turb(PRIVATE_2D_SCRATCH_ARRAY), &
                   kmld_dens(PRIVATE_2D_SCRATCH_ARRAY), &
                   kmld_temp(PRIVATE_2D_SCRATCH_ARRAY)

        ! compute index of mixing and mixed layer depth
        ! for turbulence, density and temperature criteria
        ! (hbl criteria is not recomputed as it is already done
        ! in mixing scheme)
        call get_mld_idx(Istr,Iend,Jstr,Jend, &
                kmld_turb,kmld_dens,kmld_temp)

        if (mld_crit_type == 'turbulence') then
                kmld_integ = kmld_turb
        else if (mld_crit_type == 'density') then
                kmld_integ = kmld_dens
        else if (mld_crit_type == 'temperature') then
                kmld_integ = kmld_temp
        else if (mld_crit_type == 'hbl') then
# if defined LMD_SKPP || defined GLS_MIXING
                kmld_integ = kbl
# else 
                do j=Jstr,Jend
                 do i=Istr,Iend
                  kmld_integ(i,j) = N-5 ! arbitrary ?  
                 enddo
                enddo
# endif
        endif

        call integrate_over_mld(Istr,Iend,Jstr,Jend, &
                       itrc, T_mld_nnew, T_mld_nstp,mode,kmld_integ)

        if (mode == mode_t3dmix_S .or. mode == mode_t3dmix_ISO &
                   .or. mode == mode_t3dmix_spg) then 
          call get_rate_and_entrainement_terms(Istr,Iend,Jstr,Jend,itrc, &
                                  T_mld_nnew,T_mld_nstp,kmld_integ)
#  if (!defined TS_DIF2 && !defined TS_DIF4 && !defined SPONGE_DIF2)
        else if (mode == mode_step3d) then
          call get_rate_and_entrainement_terms(Istr,Iend,Jstr,Jend,itrc, &
                                  T_mld_nnew,T_mld_nstp,kmld_integ)
#  endif
        endif
       end subroutine get_diagTS_over_mld

!==========================================================================
!==========================================================================
       subroutine get_mld_idx(Istr,Iend,Jstr,Jend, &
                       kmld_turb,kmld_dens,kmld_temp)
!--------------------------------------------------------------------------
! Purposes : - get the mld and mld vertical index using the three 
!              criteria: turbulence, density and temperature
!--------------------------------------------------------------------------
        ! Arguments
        integer, intent(in) :: Istr,Iend,Jstr,Jend
        ! Local declarations
        integer :: kmld_turb(PRIVATE_2D_SCRATCH_ARRAY), &
                   kmld_dens(PRIVATE_2D_SCRATCH_ARRAY), &
                   kmld_temp(PRIVATE_2D_SCRATCH_ARRAY) 

        call idx_mld_density(Istr,Iend,Jstr,Jend, &
            mld_crit_dens,mld_depth_ref_dens, &
            kmld_dens,mld_dens)
        call idx_mld_temperature(Istr,Iend,Jstr,Jend, &
            mld_crit_temp,mld_depth_ref_temp, &
            kmld_temp,mld_temp)
        call idx_mld_turbulence(Istr,Iend,Jstr,Jend, & 
            mld_crit_turb,mld_depth_ref_turb, &
            kmld_turb,mld_turb) 
       end subroutine get_mld_idx

!==========================================================================
!==========================================================================
       subroutine integrate_over_mld(Istr,Iend,Jstr,Jend, &
                       itrc, T_mld_nnew, T_mld_nstp,mode, &
                       kmld_integ)
!--------------------------------------------------------------------------
! Purposes : - integrate budget terms of TS diagnostics over MLD
!--------------------------------------------------------------------------

        ! Arguments
        integer, intent(in) :: Istr,Iend,Jstr,Jend,itrc
        integer, intent(in) :: mode
        integer, intent(in) :: kmld_integ(PRIVATE_2D_SCRATCH_ARRAY)
        real, intent(inout) :: T_mld_nnew(PRIVATE_2D_SCRATCH_ARRAY), &
                               T_mld_nstp(PRIVATE_2D_SCRATCH_ARRAY)

        ! Local declarations
        integer :: i,j,k,kmld
        integer :: mode_step3d=1
        integer :: mode_t3dmix_S=2
        integer :: mode_t3dmix_ISO=3
        integer :: mode_t3dmix_spg=4
        real :: cff

        do j=Jstr,Jend
          do i=Istr,Iend
            if (mode == mode_step3d) then
              TXadv_mld(i,j,itrc)=0.
              TYadv_mld(i,j,itrc)=0.
              TVadv_mld(i,j,itrc)=0.
              TVmix_mld(i,j,itrc)=0.
              THmix_mld(i,j,itrc)=0.
              TForc_mld(i,j,itrc)=0.
              Trate_mld(i,j,itrc)=0.
              Tentr_mld(i,j,itrc)=0.
              Taver_mld(i,j,itrc)=0.
            else if (mode == mode_t3dmix_S .or. mode == mode_t3dmix_ISO &
                   .or. mode == mode_t3dmix_spg) then 
              THmix_mld(i,j,itrc)=0.
              Taver_mld(i,j,itrc)=0.
#  ifdef TS_MIX_IMP
              if (mode == mode_t3dmix_ISO) then 
                TVmix_mld(i,j,itrc)=0.
              endif
#  endif
#  if defined TS_SPONGE_IMP || defined TS_MIX_IMP
              if (mode == mode_t3dmix_spg) then 
                TVmix_mld(i,j,itrc)=0.
              endif
#  endif
            endif
            T_mld_nnew(i,j)=0.
            T_mld_nstp(i,j)=0.
          enddo
        enddo
        do j=Jstr,Jend
          do i=Istr,Iend
            kmld=kmld_integ(i,j)
            do k=N,kmld,-1
              if (mode == mode_step3d) then
                TXadv_mld(i,j,itrc)=(TXadv_mld(i,j,itrc)+TXadv(i,j,k,itrc)) SWITCH rmask(i,j)
                TYadv_mld(i,j,itrc)=(TYadv_mld(i,j,itrc)+TYadv(i,j,k,itrc)) SWITCH rmask(i,j)
                TVadv_mld(i,j,itrc)=(TVadv_mld(i,j,itrc)+TVadv(i,j,k,itrc)) SWITCH rmask(i,j)
                TVmix_mld(i,j,itrc)=(TVmix_mld(i,j,itrc)+TVmix(i,j,k,itrc)) SWITCH rmask(i,j)
                THmix_mld(i,j,itrc)=(THmix_mld(i,j,itrc)+THmix(i,j,k,itrc)) SWITCH rmask(i,j)
                TForc_mld(i,j,itrc)=(TForc_mld(i,j,itrc)+TForc(i,j,k,itrc)) SWITCH rmask(i,j)
              else if (mode == mode_t3dmix_S .or. mode == mode_t3dmix_spg .or. &
                      mode == mode_t3dmix_ISO) then
                THmix_mld(i,j,itrc)=(THmix_mld(i,j,itrc)+THmix(i,j,k,itrc)) SWITCH rmask(i,j)
#  ifdef TS_MIX_IMP
                if (mode == mode_t3dmix_ISO) then 
                  TVmix_mld(i,j,itrc)=(TVmix_mld(i,j,itrc)+TVmix(i,j,k,itrc)) SWITCH rmask(i,j)
                endif
#  endif
#  if defined TS_SPONGE_IMP || defined TS_MIX_IMP
!
! TVmix was updated by the implicit sponge (or isopycnal) mixing
!
                if (mode == mode_t3dmix_spg) then 
                  TVmix_mld(i,j,itrc)=(TVmix_mld(i,j,itrc)+TVmix(i,j,k,itrc)) SWITCH rmask(i,j)
                endif
#  endif
              endif
              cff=Hz(i,j,k)/(pm(i,j)*pn(i,j))
              T_mld_nnew(i,j)=T_mld_nnew(i,j)+t(i,j,k,nnew,itrc)*cff
            enddo
!
! Mean tracer over the MLD 
! (updated in t3dmix routines if called)
!
            Taver_mld(i,j,itrc)=T_mld_nnew(i,j) &
                              /(z_w(i,j,N)-z_w(i,j,kmld-1)) &
                              *(pm(i,j)*pn(i,j)) SWITCH rmask(i,j)
          enddo
        enddo

       end subroutine integrate_over_mld

!==========================================================================
!==========================================================================
       subroutine get_rate_and_entrainement_terms(Istr,Iend,Jstr,Jend,itrc, &
                                      T_mld_nnew,T_mld_nstp,kmld_integ)
!--------------------------------------------------------------------------
! Purposes : - compute the rate and entrainement/detrainement terms for 
!              TS diagnostics integrated over MLD 
!--------------------------------------------------------------------------
        ! Arguments
        integer, intent(in) :: Istr,Iend,Jstr,Jend,itrc
        real, intent(inout) :: T_mld_nnew(PRIVATE_2D_SCRATCH_ARRAY), &
                T_mld_nstp(PRIVATE_2D_SCRATCH_ARRAY)
        integer,intent(in) :: kmld_integ(PRIVATE_2D_SCRATCH_ARRAY)
        ! Local declarations
        integer :: i,j,k,kmld
        real :: cff

        do j=Jstr,Jend
          do i=Istr,Iend
            if (kbl_nstp(i,j).eq.0) kbl_nstp(i,j)=kmld_integ(i,j)
            kmld=kbl_nstp(i,j)
            do k=N,kmld,-1
              cff=Hz_bak(i,j,k)/(pm(i,j)*pn(i,j))
              T_mld_nstp(i,j)=T_mld_nstp(i,j)+ &
                             t(i,j,k,nstp,itrc)*cff
            enddo
            if (itrc .eq. NT) kbl_nstp(i,j)=kmld_integ(i,j)
          enddo
        enddo
        do j=Jstr,Jend
          do i=Istr,Iend
            Trate_mld(i,j,itrc)=(T_mld_nnew(i,j)-T_mld_nstp(i,j))/dt SWITCH rmask(i,j)
            Tentr_mld(i,j,itrc)=(Trate_mld(i,j,itrc)- &
                                 TXadv_mld(i,j,itrc)- &
                                 TYadv_mld(i,j,itrc)- &
                                 TVadv_mld(i,j,itrc)- &
                                 TVmix_mld(i,j,itrc)- &
                                 THmix_mld(i,j,itrc)- &
                                 TForc_mld(i,j,itrc)) SWITCH rmask(i,j)
          enddo
        enddo

       end subroutine get_rate_and_entrainement_terms
# endif /* DIAGNOSTICS_TS_MLD */
      end module module_tracer_budget_mld

