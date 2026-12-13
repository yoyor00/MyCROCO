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
#if defined DIAGNOSTICS_DIAPYCNAL && defined AVERAGES
!
!---------------------------------------------------------------
! Write diagnostics fields at requested levels into diagnostics
! netCDF file.

!---------------------------------------------------------------
!
      subroutine wrt_diags_diapycnal_avg

      USE croco_namelist, ONLY: nrpfdiags_diapycnal_avg, diags_diapycnalname_avg
# if defined MPI & !defined PARALLEL_FILES
      use mpi
# endif
      implicit none
      integer ierr,  record, lstr, lvar, lenstr
     &   , start(2), count(2), ibuff(4), nf_fwrite, type
# if defined MPI & !defined PARALLEL_FILES
      integer status(MPI_STATUS_SIZE), blank
# endif
# include "param.h"
# include "scalars.h"
# include "ncscrum.h"
# include "forces.h"
# include "grid.h"
# include "ocean2d.h"
# include "ocean3d.h"
# include "mixing.h"
# include "diags_diapycnal.h"
# include "mpi_cpl.h"
# ifdef SEDIMENT
#  include "sediment.h"
# endif
# ifdef BBL
#  include "bbl.h"
# endif
# ifdef SOLVE3D
      integer tile,itrc,i,j,k
#  ifdef SEDIMENT
     &      , indxWrk
#  endif
#  include "work.h"
# endif
# include "netcdf.inc"
# if defined MPI & !defined PARALLEL_FILES & !defined NC4PAR
      if (mynode.gt.0) then
        call MPI_Recv (blank, 1, MPI_INTEGER, mynode-1,
     &                 1, MPI_COMM_WORLD, status, ierr)
      endif
# endif
!
! Create/open diagnostic file; write grid arrays, if so needed.
!
      call def_diags_diapycnal_avg (nciddiags_diapycnal_avg, nrecdiags_diapycnal_avg, ierr)
      if (ierr .ne. nf_noerr) goto 99
      lstr=lenstr(diags_diapycnalname_avg)
!                                          !!! WARNING: Once time
! Set record within the file.              !!! stepping has been
!
                                           !!! started, it is assumed
      if (iic.eq.0) nrecdiags_diapycnal_avg=nrecdiags_diapycnal_avg+1  !!! that global history
      if (nrpfdiags_diapycnal_avg.eq.0) then            !!! record index "nrecdiags_diapycnal"
        record=nrecdiags_diapycnal_avg                  !!! is advanced by main.
      else
        record=1+mod(nrecdiags_diapycnal_avg-1, nrpfdiags_diapycnal_avg)
      endif
!
!---------------------------------------------------------------
! Write out evolving model variables:
!---------------------------------------------------------------
!
! Time step number and record numbers.
!
      type=filetype_diags_diapycnal_avg
!
      ibuff(1)=iic
      ibuff(2)=nrecrst
      ibuff(3)=nrechis
      ibuff(4)=nrecdiags_diapycnal_avg
      start(1)=1
      start(2)=record
      count(1)=4
      count(2)=1
      ierr=nf_put_vara_int (nciddiags_diapycnal_avg,
     &                       diags_diapycnalTstep_avg,
     &                       start, count, ibuff)
      if (ierr .ne. nf_noerr) then
        write(stdout,1) 'time_step_avg', record, ierr
     &                  MYID
        goto 99                                           !--> ERROR
      endif
!
! Averaged diag Time
!
      ierr=nf_put_var1_FTYPE (nciddiags_diapycnal_avg,
     &                       diags_diapycnalTime_avg,
     &                       record, timediags_diapycnal_avg
     &  - dia_diapycnal_avg_origin_in_sec
     & )
      if (ierr .ne. nf_noerr) then
        lvar=lenstr(vname(1,indxTime))
        write(stdout,1) vname(1,indxTime)(1:lvar), record, ierr
     &                  MYID
        goto 99                                           !--> ERROR
      endif

!---------------------------------------------------------------
! Diapycnal diagnostic variables.
!---------------------------------------------------------------
!
!

      if (wrtdiags_diapycnal_avg(1)) then

         call fillvalue3d(bflux_avg,nciddiags_diapycnal_avg,
     &                      diags_diapycnalbflux_avg,
     &                      vname(1,indxdiapycnalbflux),
     &                      record,r3dvar,type)

         call fillvalue3d(diffusivity_avg,nciddiags_diapycnal_avg,
     &                      diags_diapycnaldiff_avg,
     &                      vname(1,indxdiapycnaldiffusivity),
     &                      record,r3dvar,type)

         call fillvalue3d(gradb2_avg,nciddiags_diapycnal_avg,
     &                      diags_diapycnalgradb2_avg,
     &                      vname(1,indxdiapycnalgradb2),
     &                      record,r3dvar,type)

      endif

!---------------------------------------------------------------

        do itrc=1,ntrc_diapycnal_trhs
          if (wrtdiags_diapycnal_avg(1)) then

!
! indxTrhs
!
           workr=Trhs_avg(:,:,:,itrc)
           call fillvalue3d(workr,nciddiags_diapycnal_avg,
     &                      diags_diapycnalTrhs_avg(itrc),
     &                      vname(1,indxdiapycnalTrhs+itrc-1),
     &                      record,r3dvar,type)
          endif
        enddo
!---------------------------------------------------------------

!


  1   format(/1x,'WRT_DIAGS_DIAPYCNAL_AVG ERROR while writing variable ''', A,
     &          ''' into diag file.', /11x, 'Time record:',
     &                   I6,3x,'netCDF error code',i4,3x,a,i4)
      goto 100
  99  may_day_flag=3
 100  continue

!
!---------------------------------------------------------------
! Synchronize netCDF file to disk to allow other processes
! to access data immediately after it is written.
!---------------------------------------------------------------
!
# if defined MPI & !defined PARALLEL_FILES & !defined NC4PAR
      ierr=nf_close (nciddiags_diapycnal_avg)
      if (nrpfdiags_diapycnal_avg.gt.0 .and. record.ge.nrpfdiags_diapycnal_avg)
     &            nciddiags_diapycnal_avg=-1
# else
      if (nrpfdiags_diapycnal_avg.gt.0 .and. record.ge.nrpfdiags_diapycnal_avg) then
        ierr=nf_close (nciddiags_diapycnal_avg)
        nciddiags_diapycnal_avg=-1
      else
        ierr=nf_sync(nciddiags_diapycnal_avg)
      endif
# endif


      if (ierr .eq. nf_noerr) then
        MPI_master_only write(stdout,'(6x,A,2(A,I4,1x),A,I3)')
     &            'WRT_DIAGS_DIAPYCNAL_AVG -- wrote',
     &            ' diag fields into time record =', record, '/',
     &             nrecdiags_diapycnal_avg  MYID
      else
        MPI_master_only write(stdout,'(/1x,2A/)')
     &             'WRT_DIAGS_DIAPYCNAL_AVG ERROR: Cannot ',
     &             'synchronize/close diag netCDF file.'
        may_day_flag=3
      endif

# if defined MPI & !defined PARALLEL_FILES & !defined NC4PAR
      if (mynode .lt. NNODES-1) then
        call MPI_Send (blank, 1, MPI_INTEGER, mynode+1,
     &                        1, MPI_COMM_WORLD,  ierr)
      endif
# endif
      return
      end

#else
      subroutine wrt_diags_diapycnal_avg_empty
      end
#endif /* (DIAGNOSTICS_DIAPYCNAL) */
