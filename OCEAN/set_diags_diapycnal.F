#include "cppdefs.h"

#if defined DIAGNOSTICS_DIAPYCNAL
      subroutine compute_buoyancy_gradient (tile)
!
      implicit none
      integer tile
# include "param.h"
# include "private_scratch.h"
# include "compute_tile_bounds.h"
      call compute_buoyancy_gradient_tile (Istr,Iend,Jstr,Jend)
      return
      end

      subroutine compute_buoyancy_gradient_tile (Istr,Iend,Jstr,Jend)
!
!======================================================================
! Compute adiabatic buoyancy gradients (in sigma coordinates)
! used to diagnose diapycnal fluxes and diapycnal velocity
! (DIAGNOSTICS_DIAPYCNAL)
!======================================================================
!
      USE croco_namelist, ONLY: rho0
      implicit none
# include "param.h"
      integer Istr,Iend,Jstr,Jend, i,j,k,
     &        imin,imax,jmin,jmax
      real cff,cff2,dpth
# include "grid.h"
# include "ocean3d.h"
# include "scalars.h"
# include "diags_diapycnal.h"
!
# include "compute_auxiliary_bounds.h"
!
# include "compute_buoyancy_gradient.h"

      return
      end
#else
      subroutine compute_buoyancy_gradient_empty
      end
#endif /* DIAGNOSTICS_DIAPYCNAL */


!======================================================================

#if defined DIAGNOSTICS_DIAPYCNAL

      subroutine set_diags_diapycnal (tile)
      implicit none
      integer tile
# include "param.h"
# include "private_scratch.h"
# include "compute_tile_bounds.h"
      call set_diags_diapycnal_tile (istr,iend,jstr,jend,tile)
      return
      end

      subroutine set_diags_diapycnal_tile (istr,iend,jstr,jend,tile)
!
      USE croco_namelist, ONLY: rho0
      implicit none
# include "param.h"
      integer istr,iend,jstr,jend, i,j, itrc, k,
     &        imin,imax,jmin,jmax,tile
      real cff, cff1, eps
      parameter (eps=1.D-20)
      real gradb2_min
!     Lower bound of |grad b|^2 [s-4] used in K_dia = bflux/|grad b|^2.
!     1.D-18 corresponds to N2 ~ 1.e-9 s-2 for a vertical gradient only.
!     sqrt(gradb2_min) is used as lower bound of |grad b| for w_dia.
      parameter (gradb2_min=1.D-18)
      real alfa(PRIVATE_2D_SCRATCH_ARRAY),
     &     beta(PRIVATE_2D_SCRATCH_ARRAY),
     &     rx(PRIVATE_2D_SCRATCH_ARRAY),
     &     dZx(PRIVATE_2D_SCRATCH_ARRAY),
     &     gradbuoy(PRIVATE_2D_SCRATCH_ARRAY,N),
     &     TF_xHmix_rot(PRIVATE_2D_SCRATCH_ARRAY,N,NTA),
     &     TF_yHmix_rot(PRIVATE_2D_SCRATCH_ARRAY,N,NTA),
     &     TF_zHmix_rot(PRIVATE_2D_SCRATCH_ARRAY,N,NTA),
     &     TF_zVmix_rot(PRIVATE_2D_SCRATCH_ARRAY,N,NTA)
# include "scalars.h"
# include "grid.h"
# include "ocean3d.h"
# ifdef DIAGNOSTICS_TS
#  include "diagnostics.h"
# endif
# include "diags_diapycnal.h"
# include "compute_auxiliary_bounds.h"

!
!======================================================================
! Online diagnostics of diapycnal diffusivity and velocity
!
! The adiabatic buoyancy gradient (dbdx, dbdy, dbdz) is computed
! in compute_buoyancy_gradient (called in step.F after rho_eos).
!
! The diffusive tracer fluxes (TF_xHmix, TF_yHmix, TF_zHmix,
! TF_zVmix) are stored in step3d_t and t3dmix routines.
!
! Called at the beginning of each time step (step.F): the fluxes
! and gradients are those of the previous time step.
!
! Outputs:
!   bflux       : diapycnal buoyancy flux  - F_b . grad(b)
!                                                     [m2 s-5]
!   diffusivity : diapycnal diffusivity
!                 - F_b . grad(b) / |grad(b)|^2       [m2 s-1]
!   Trhs(1)     : r.h.s. of buoyancy equation (diabatic terms)
!                 integrated over the cell volume     [m4 s-3]
!   Trhs(2)     : diapycnal velocity (local value)
!                 Trhs(1)/(cell volume)/|grad(b)|     [m s-1]
!   Trhs(3)     : rate of change of buoyancy (volume
!                 integrated)                         [m4 s-3]
!   Trhs(4)     : advection of buoyancy (volume
!                 integrated)                         [m4 s-3]
!   Trhs(4+i)   : r.h.s. of passive tracer i (volume
!                 integrated)                         [unit m3 s-1]
!
!   Volume integrated terms follow the DIAGNOSTICS_TS convention.
!======================================================================
!
!
! Product of diffusive fluxes and buoyancy gradients
! (on sigma-levels)
!
#  include "compute_diapycnal_fluxes.h"
!
! Norm of the 3D buoyancy gradient (gradbuoy) using
! horizontal (instead of sigma) derivatives
!
#  include "compute_buoyancy_gradient_horizontal.h"

      do k=1,N

          call alfabeta_k_tile(Istr,Iend,Jstr,Jend,k,alfa,beta)

          do j=Jstr,Jend
              do i=Istr,Iend
!
! Tracer diagnostic terms are cell-volume integrals: the
! buoyancy budget terms are kept volume integrated (as in
! DIAGNOSTICS_TS); cff1 = 1/(cell volume) is only used for
! the local diapycnal velocity.
!
                  cff1 = pm(i,j)*pn(i,j)/Hz(i,j,k)

                  ! r.h.s. of buoyancy equation
                  Trhs(i,j,k,1)=  (  alfa(i,j)*TVmix(i,j,k,1)
     &                             + alfa(i,j)*TForc(i,j,k,1)
     &                             + alfa(i,j)*THmix(i,j,k,1)
#  ifdef SALINITY
     &                             - beta(i,j)*TVmix(i,j,k,2)
     &                             - beta(i,j)*TForc(i,j,k,2)
     &                             - beta(i,j)*THmix(i,j,k,2)
#  endif
     &                             ) * g

                  ! divide by the buoyancy gradient amplitude
                  ! to get the diapycnal velocity
                  ! (same lower bound as for the diffusivity)
                  Trhs(i,j,k,2)=  Trhs(i,j,k,1) * cff1
     &                         / max(sqrt(gradb2_min), gradbuoy(i,j,k))

                  ! rate in buoyancy equation
                  Trhs(i,j,k,3)=  (  alfa(i,j)*Trate(i,j,k,1)
#  ifdef SALINITY
     &                             - beta(i,j)*Trate(i,j,k,2)
#  endif
     &                             ) * g

                  ! advection in buoyancy equation
                  Trhs(i,j,k,4)=  (  alfa(i,j)*TXadv(i,j,k,1)
     &                             + alfa(i,j)*TYadv(i,j,k,1)
     &                             + alfa(i,j)*TVadv(i,j,k,1)
#  ifdef SALINITY
     &                             - beta(i,j)*TXadv(i,j,k,2)
     &                             - beta(i,j)*TYadv(i,j,k,2)
     &                             - beta(i,j)*TVadv(i,j,k,2)
#  endif
     &                             ) * g

                  ! diapycnal buoyancy flux
                  bflux(i,j,k) = - g * (
     &                            alfa(i,j)* TF_xHmix_rot(i,j,k,1)
     &                          + alfa(i,j)* TF_yHmix_rot(i,j,k,1)
     &                          + alfa(i,j)* TF_zHmix_rot(i,j,k,1)
     &                          + alfa(i,j)* TF_zVmix_rot(i,j,k,1)
#  ifdef SALINITY
     &                          - beta(i,j)* TF_xHmix_rot(i,j,k,2)
     &                          - beta(i,j)* TF_yHmix_rot(i,j,k,2)
     &                          - beta(i,j)* TF_zHmix_rot(i,j,k,2)
     &                          - beta(i,j)* TF_zVmix_rot(i,j,k,2)
#  endif
     &                              )

                  ! squared norm of the buoyancy gradient (output to
                  ! build the gradient-weighted effective diffusivity
                  ! <bflux>/<gradb2> from time/space averages)
                  gradb2(i,j,k) = gradbuoy(i,j,k)**2

                  ! diapycnal diffusivity; the denominator is bounded
                  ! below by gradb2_min to avoid unbounded values where
                  ! the buoyancy gradient vanishes (e.g. weak or
                  ! unstable stratification)
                  diffusivity(i,j,k)  = bflux(i,j,k)
     &                          / max(gradb2_min, gradbuoy(i,j,k)**2 )

#  if defined PASSIVE_TRACER
                  ! r.h.s. for passive tracers
                  do itrc=1,ntrc_pas
                    Trhs(i,j,k,4+itrc)=( TVmix(i,j,k,itpas+itrc-1)
     &                                 + TForc(i,j,k,itpas+itrc-1)
     &                                 + THmix(i,j,k,itpas+itrc-1)
     &                                 )
                  enddo
#  endif

              enddo
          enddo
      enddo

      return
      end
#else /* DIAGNOSTICS_DIAPYCNAL */
      subroutine set_diags_diapycnal_empty
      end
#endif /* DIAGNOSTICS_DIAPYCNAL */
