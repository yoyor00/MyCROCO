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
#if defined DIAGNOSTICS_DIAPYCNAL
!
!---------------------------------------------------------------
! Write diagnostics fields at requested levels into diagnostics
! netCDF file.

!---------------------------------------------------------------
!
      subroutine wrt_diags_diapycnal

      USE croco_namelist, ONLY: nrpfdiags_diapycnal, diags_diapycnalname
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
# include "diagnostics.h"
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
      call def_diags_diapycnal (nciddiags_diapycnal, nrecdiags_diapycnal, ierr)
      if (ierr .ne. nf_noerr) goto 99
      lstr=lenstr(diags_diapycnalname)
!                                          !!! WARNING: Once time
! Set record within the file.              !!! stepping has been
!
                                           !!! started, it is assumed
      if (iic.eq.0) nrecdiags_diapycnal=nrecdiags_diapycnal+1  !!! that global history
      if (nrpfdiags_diapycnal.eq.0) then            !!! record index "nrecdiags_diapycnal"
        record=nrecdiags_diapycnal                  !!! is advanced by main.
      else
        record=1+mod(nrecdiags_diapycnal-1, nrpfdiags_diapycnal)
      endif
!
!---------------------------------------------------------------
! Write out evolving model variables:
!---------------------------------------------------------------
!
! Time step number and record numbers.
!
      type=filetype_diags_diapycnal
!
      ibuff(1)=iic
      ibuff(2)=nrecrst
      ibuff(3)=nrechis
      ibuff(4)=nrecdiags_diapycnal
      start(1)=1
      start(2)=record
      count(1)=4
      count(2)=1
      ierr=nf_put_vara_int (nciddiags_diapycnal, diags_diapycnalTstep,
     &                                            start, count, ibuff)
      if (ierr .ne. nf_noerr) then
        write(stdout,1) 'time_step', record, ierr
     &                  MYID
        goto 99                                           !--> ERROR
      endif
!
! Time
!
      ierr=nf_put_var1_FTYPE (nciddiags_diapycnal, diags_diapycnalTime, record, time
     &  - dia_diapycnal_origin_in_sec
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
      if (wrtdiags_diapycnal(1)) then

         call fillvalue3d(bflux,nciddiags_diapycnal,
     &                      diags_diapycnalbflux,
     &                      vname(1,indxdiapycnalbflux),
     &                      record,r3dvar,type)

         call fillvalue3d(diffusivity,nciddiags_diapycnal,
     &                      diags_diapycnaldiff,
     &                      vname(1,indxdiapycnaldiffusivity),
     &                      record,r3dvar,type)

         call fillvalue3d(gradb2,nciddiags_diapycnal,
     &                      diags_diapycnalgradb2,
     &                      vname(1,indxdiapycnalgradb2),
     &                      record,r3dvar,type)

      endif

!---------------------------------------------------------------

        do itrc=1,ntrc_diapycnal_trhs
          if (wrtdiags_diapycnal(1)) then

!
! indxTrhs
!

           workr=Trhs(:,:,:,itrc)
!           workr=TXadv(:,:,:,itrc)
           call fillvalue3d(workr,nciddiags_diapycnal,diags_diapycnalTrhs(itrc),
     &                      vname(1,indxdiapycnalTrhs+itrc-1),
     &                      record,r3dvar,type)


          endif
        enddo
!---------------------------------------------------------------


  1   format(/1x,'WRT_DIAGS_DIAPYCNAL ERROR while writing variable ''', A,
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
      ierr=nf_close (nciddiags_diapycnal)
      if (nrpfdiags_diapycnal.gt.0 .and. record.ge.nrpfdiags_diapycnal) nciddiags_diapycnal=-1
# else
      if (nrpfdiags_diapycnal.gt.0 .and. record.ge.nrpfdiags_diapycnal) then
        ierr=nf_close (nciddiags_diapycnal)
        nciddiags_diapycnal=-1
      else
        ierr=nf_sync(nciddiags_diapycnal)
      endif
# endif


      if (ierr .eq. nf_noerr) then
        MPI_master_only write(stdout,'(6x,A,2(A,I4,1x),A,I3)')
     &            'WRT_DIAGS_DIAPYCNAL -- wrote',
     &            ' diag fields into time record =', record, '/',
     &             nrecdiags_diapycnal  MYID
      else
        MPI_master_only write(stdout,'(/1x,2A/)')
     &             'WRT_DIAGS_DIAPYCNAL ERROR: Cannot ',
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
      subroutine wrt_diags_diapycnal_empty
      end
#endif /* (DIAGNOSTICS_DIAPYCNAL) */
