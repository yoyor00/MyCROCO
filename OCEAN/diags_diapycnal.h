! This is include file "diags_diapycnal.h"
!  ==== == ======= ==== ==================
!
! Arrays for the online diagnostics of diapycnal mixing
! (DIAGNOSTICS_DIAPYCNAL)
!
#ifdef DIAGNOSTICS_DIAPYCNAL
!
! Output fields:
!   bflux       : diapycnal buoyancy flux
!   diffusivity : diapycnal diffusivity
!   gradb2      : squared norm of the 3D buoyancy gradient |grad b|^2
!                 (use <bflux>/<gradb2> for a gradient-weighted
!                  effective diffusivity)
!   Trhs        : buoyancy budget terms + r.h.s. of passive tracers
!                 (see set_diags_diapycnal.F)
!
      real bflux(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE bflux(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real diffusivity(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE diffusivity(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real gradb2(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE gradb2(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real Trhs(GLOBAL_2D_ARRAY,N,ntrc_diapycnal_trhs)
!CSDISTRIBUTE_RESHAPE Trhs(BLOCK_PATTERN,*) BLOCK_CLAUSE

      common /diag_bflux/bflux
     &       /diag_diffusivity/diffusivity
     &       /diag_gradb2/gradb2
     &       /diag_Trhs/Trhs

# ifdef AVERAGES
      real timediags_diapycnal_avg
      real bflux_avg(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE bflux_avg(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real diffusivity_avg(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE diffusivity_avg(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real gradb2_avg(GLOBAL_2D_ARRAY,N)
!CSDISTRIBUTE_RESHAPE gradb2_avg(BLOCK_PATTERN,*) BLOCK_CLAUSE
      real Trhs_avg(GLOBAL_2D_ARRAY,N,ntrc_diapycnal_trhs)
!CSDISTRIBUTE_RESHAPE Trhs_avg(BLOCK_PATTERN,*) BLOCK_CLAUSE

      common /diag_timediags_diapycnal_avg/timediags_diapycnal_avg
     &       /diag_bflux_avg/bflux_avg
     &       /diag_diffusivity_avg/diffusivity_avg
     &       /diag_gradb2_avg/gradb2_avg
     &       /diag_Trhs_avg/Trhs_avg
# endif
!
! Tracer budget terms (shared with DIAGNOSTICS_TS when defined,
! see diagnostics.h). All terms are integrated over the cell volume,
! in (unit of tracer) m3 s-1.
!
# ifndef DIAGNOSTICS_TS
      real THmix(GLOBAL_2D_ARRAY,N,NT)
      real TVmix(GLOBAL_2D_ARRAY,N,NT)
      real TForc(GLOBAL_2D_ARRAY,N,NT)
      real Trate(GLOBAL_2D_ARRAY,N,NT)
      real TXadv(GLOBAL_2D_ARRAY,N,NT)
      real TYadv(GLOBAL_2D_ARRAY,N,NT)
      real TVadv(GLOBAL_2D_ARRAY,N,NT)

      common /diag_TForc/TForc
     &       /diag_THmix/THmix
     &       /diag_TVmix/TVmix
     &       /diag_Trate/Trate
     &       /diag_TXadv/TXadv
     &       /diag_TYadv/TYadv
     &       /diag_TVadv/TVadv
# endif
!
! Adiabatic buoyancy gradients in sigma coordinates
! (computed in compute_buoyancy_gradient)
!
      real dbdx(GLOBAL_2D_ARRAY,N)
      real dbdy(GLOBAL_2D_ARRAY,N)
      real dbdz(GLOBAL_2D_ARRAY,0:N)

      common /diag_dbdx/dbdx
     &       /diag_dbdy/dbdy
     &       /diag_dbdz/dbdz
!
! Diffusive tracer fluxes, using the advective sign convention
! (i.e. tendency = - divergence of flux), in (unit of tracer) m3 s-1:
!   TF_xHmix, TF_yHmix : horizontal fluxes at u- and v-points
!                        (lateral mixing + diffusive part of the
!                         horizontal advection scheme)
!   TF_zHmix           : vertical flux at w-points due to rotated
!                        lateral mixing
!   TF_zVmix           : vertical flux at w-points due to vertical
!                        mixing + diffusive part of the vertical
!                        advection scheme (active tracers). For the
!                        other tracers, only the diffusive part of
!                        the vertical advection scheme, moved from
!                        TVadv to TVmix (see diagnostics.h when
!                        DIAGNOSTICS_TS is defined).
!
      real TF_xHmix(GLOBAL_2D_ARRAY,N,NTA)
      real TF_yHmix(GLOBAL_2D_ARRAY,N,NTA)
      real TF_zHmix(GLOBAL_2D_ARRAY,0:N,NTA)

      common /diag_TF_xHmix/TF_xHmix
     &       /diag_TF_yHmix/TF_yHmix
     &       /diag_TF_zHmix/TF_zHmix
# ifndef DIAGNOSTICS_TS
      real TF_zVmix(GLOBAL_2D_ARRAY,0:N,ntrc_diavadv)
      common /diag_TF_zVmix/TF_zVmix
# endif

#endif /* DIAGNOSTICS_DIAPYCNAL */
