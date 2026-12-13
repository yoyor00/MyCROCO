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
#if (defined DIAGNOSTICS_DIAPYCNAL && defined AVERAGES)

      subroutine set_diags_diapycnal_avg(tile)

!      USE param
      implicit none
      integer tile
# include "param.h"
# include "compute_tile_bounds.h"
      call set_diags_diapycnal_avg_tile(Istr,Iend,Jstr,Jend)
      return
      end

      subroutine set_diags_diapycnal_avg_tile(Istr,Iend,Jstr,Jend)
#ifdef DIAGNOSTICS_DIAPYCNAL
      use croco_namelist, only: ldefdiags_diapycnal_avg, ntsdiags_diapycnal_avg,
     &     nwrtdiags_diapycnal_avg
#endif
!
! Compute time-averaged fields within a tile.
! ------- ------------- ------ ------ - -----
! Because of syncronization issues, the delayed mode averaging
! procedure is used. This procedure implies that all fields to be
! averaged are sampled during the next time step, rather than at
! the end of the time step when they were computed.
!
! Although this algorithm results in somewhat awkward controlling
! logic it has the advantage that all fields to be sampled
! correspond to exactly the same time, which is time step "n".
! Particularly, this is done this way because vertical velocity
! corresponding to the newly computed horizontal velocities
! becomes available only during the following time step.
! The same applies to the density field.
!
! The algorithm consists of three logical blocks: (1) initialization
! of the averages arrays: when mod(ilc-1,navg).eq.1 the target arrays
! are set to the first contribution; (2) accumulation of averaged
! data, when mod(ilc-1,navg).gt.1; and (3) adding the last
! contribution and scaling.
!
      implicit none
      integer Istr,Iend,Jstr,Jend, i,j, itrc, k, ilc
      real    cff, cff1
# include "param.h"
# include "scalars.h"
# include "ncscrum.h"
# include "grid.h"
# include "ocean2d.h"
# include "ocean3d.h"
# include "averages.h"
# include "diags_diapycnal.h"
!
# include "compute_auxiliary_bounds.h"
!
      ilc=1+iic-ntstart   ! number of time step since restart
!
! calculation of averaged fluxes will only be performed if ntsdiags_diapycnal_avg
! is a positive number
!
      if (ilc.gt.ntsdiags_diapycnal_avg) then

        if (mod(ilc-ntsdiags_diapycnal_avg,nwrtdiags_diapycnal_avg).eq.1
     &                    .OR. nwrtdiags_diapycnal_avg.eq.1) then
          cff =1.0
          cff1=0.0
          if (ZEROTH_TILE) then
            timediags_diapycnal_avg=time
!             MPI_master_only write(*,*) 'started averaging pv',iic,
!     &                             ntsdiags_diapycnal_avg,nwrtdiags_diapycnal_avg
          endif
        elseif (mod(ilc-ntsdiags_diapycnal_avg,nwrtdiags_diapycnal_avg).gt.1) then
          cff =1.0
          cff1=1.0
          if (ZEROTH_TILE) then
           timediags_diapycnal_avg=timediags_diapycnal_avg+time
          endif
        elseif (mod(ilc-ntsdiags_diapycnal_avg,nwrtdiags_diapycnal_avg).eq.0) then
          cff =1.0/float(nwrtdiags_diapycnal_avg)
          cff1=1.0
          if (ZEROTH_TILE) then
            timediags_diapycnal_avg=cff*(timediags_diapycnal_avg+time)
!            MPI_master_only write(*,*) 'finished averaging pv',
!     &                 iic,ntsdiags_diapycnal_avg,nwrtdiags_diapycnal_avg
          endif
        endif

        do itrc=1,ntrc_diapycnal_trhs
          do k=1,N
            do j=JstrR,JendR
              do i=IstrR,IendR
                Trhs_avg(i,j,k,itrc) = cff *
     &                     ( cff1*Trhs_avg(i,j,k,itrc) +
     &                            Trhs(i,j,k,itrc) )
              enddo
            enddo
          enddo
        enddo

# if defined DIAGNOSTICS_DIAPYCNAL
          do k=1,N
            do j=JstrR,JendR
              do i=IstrR,IendR
                bflux_avg(i,j,k) = cff *
     &                     ( cff1*bflux_avg(i,j,k) +
     &                            bflux(i,j,k) )
                diffusivity_avg(i,j,k) = cff *
     &                     ( cff1*diffusivity_avg(i,j,k) +
     &                            diffusivity(i,j,k) )
                gradb2_avg(i,j,k) = cff *
     &                     ( cff1*gradb2_avg(i,j,k) +
     &                            gradb2(i,j,k) )
              enddo
            enddo
          enddo
# endif


      endif

      return
      end
#else /* DIAGNOSTICS_DIAPYCNAL && AVERAGES */
      subroutine set_diags_diapycnal_avg_empty
      end
#endif /* DIAGNOSTICS_DIAPYCNAL && AVERAGES */
