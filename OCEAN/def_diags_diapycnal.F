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
#ifndef AVRH
# include "cppdefs.h"
#endif
#ifdef DIAGNOSTICS_DIAPYCNAL

# ifndef AVRH
      subroutine def_diags_diapycnal (ncid, total_rec, ierr)
# else
      subroutine def_diags_diapycnal_avg(ncid, total_rec, ierr)
# endif
!
!---------------------------------------------------------------
! Create diag data NetCDF file:
! Define its variables, dimensions, and attributes
!---------------------------------------------------------------
!
      use croco_namelist, only: ldefdiags_diapycnal,
     &     nwrtdiags_diapycnal, nrpfdiags_diapycnal,
     &     diags_diapycnalname
#ifdef AVERAGES
      use croco_namelist, only: ldefdiags_diapycnal_avg,
     &     ntsdiags_diapycnal_avg, nwrtdiags_diapycnal_avg,
     &     nrpfdiags_diapycnal_avg, diags_diapycnalname_avg
#endif
      use tools_calendar, only: tool_check_output_origin

# ifdef NC4PAR
      use mpi
# endif
      implicit none
# include "param.h"
# include "mixing.h"
# include "ncscrum.h"
# include "scalars.h"
# include "strings.h"
# include "diags_diapycnal.h"
# include "netcdf.inc"
# ifdef NC4PAR
#  include "mpi_cpl.h"
# endif
      logical create_new_file, res
      integer ncid, total_rec, ierr, rec, lstr,lvar,lenstr, timedim
     &      , r2dgrd(3),u2dgrd(3),v2dgrd(3),auxil(2),checkdims
# ifdef SOLVE3D
     &      , r3dgrd(4),  u3dgrd(4), v3dgrd(4),  w3dgrd(4), itrc
     &      , p2dgrd(3), p3dgrd(4), pw3dgrd(4)
# endif
# ifdef NC4PAR
     &      , csize,cmode
# endif

      character*60 text

!
# ifndef AVRH

#  define ncname diags_diapycnalname
#  define rec_per_file nrpfdiags_diapycnal
#  define wrt wrtdiags_diapycnal
#  define vidTime diags_diapycnalTime
#  define vidOrigin dia_diapycnal_origin_in_sec
#  define vidTstep diags_diapycnalTstep

#   define viddiags_bflux diags_diapycnalbflux
#   define viddiags_diff diags_diapycnaldiff
#   define viddiags_gradb2 diags_diapycnalgradb2
#  define viddiags_Trhs diags_diapycnalTrhs

# else

#  define ncname diags_diapycnalname_avg
#  define rec_per_file nrpfdiags_diapycnal_avg
#  define wrt wrtdiags_diapycnal_avg
#  define vidTime diags_diapycnalTime_avg
#  define vidOrigin dia_diapycnal_avg_origin_in_sec
#  define vidTstep diags_diapycnalTstep_avg

#   define viddiags_bflux diags_diapycnalbflux_avg
#   define viddiags_diff diags_diapycnaldiff_avg
#   define viddiags_gradb2 diags_diapycnalgradb2_avg
#  define viddiags_Trhs diags_diapycnalTrhs_avg

# endif
!
      if (may_day_flag.ne.0) return      !-->  EXIT
!
      ierr=0
      lstr=lenstr(ncname)
      if (rec_per_file.gt.0) then
        lvar=total_rec-(1+mod(total_rec-1, rec_per_file))
        call insert_time_index (ncname, lstr, lvar, ierr)
        if (ierr .ne. 0) goto 99
      else
        lvar=0
      endif
!
!  Create a new diagnostics data file.
!-------------------------------------
!
! Create a new file only at the first record of a file; otherwise open
! the existing file and append (restart-safe: never overwrite a file
! that already holds records from a previous run segment).
      if (lvar.eq.total_rec-1) then
#  ifndef AVRH
         create_new_file=ldefdiags_diapycnal
#  else
         create_new_file=ldefdiags_diapycnal_avg
#  endif
      else
        create_new_file=.false.
      endif

!
      if (ncid.ne.-1) create_new_file=.false.
# if defined MPI & !defined PARALLEL_FILES  & !defined NC4PAR
      if (mynode.gt.0) create_new_file=.false.
# endif
!
 10   if (create_new_file) then
        lstr=lenstr(ncname)
# ifndef NC4PAR
        ierr=nf_create(ncname(1:lstr),NF_CLOBBER,ncid)
# else
        cmode = ior(nf_netcdf4,nf_classic_model)
        cmode = ior(cmode, nf_mpiio)
        csize=xi_rho*eta_rho/NNODES
        MPI_master_only write(stdout,*)'CREATE DIAG NC4 PARALLEL FILE'
        ierr=nf_create_par(ncname(1:lstr),cmode,
     &        MPI_COMM_WORLD,MPI_INFO_NULL,ncid)
# endif
        if (ierr.ne.nf_noerr) then
          write(stdout,11) ncname(1:lstr)
          may_day_flag=3
          return                         !-->  EXIT
        endif

!
! Put global attributes.
! --- ------ -----------
!
        call put_global_atts (ncid, ierr)
        if (ierr.ne.nf_noerr) then
          write(stdout,11) ncname(1:lstr)
          may_day_flag=3
          return                         !-->  EXIT
        endif
!
! Define dimensions of staggered fields.
! ------ ---------- -- --------- -------
!
        ierr=nf_def_dim (ncid, 'xi_rho',   xi_rho,   r2dgrd(1))
        ierr=nf_def_dim (ncid, 'xi_u',     xi_u,     u2dgrd(1))
        ierr=nf_def_dim (ncid, 'eta_rho',  eta_rho,  r2dgrd(2))
        ierr=nf_def_dim (ncid, 'eta_v',    eta_v,    v2dgrd(2))
# ifdef SOLVE3D
        ierr=nf_def_dim (ncid, 's_rho',    N,        r3dgrd(3))
        ierr=nf_def_dim (ncid, 's_w',      N+1,      w3dgrd(3))
# endif
        ierr=nf_def_dim (ncid, 'time', nf_unlimited, timedim)
        ierr=nf_def_dim (ncid, 'auxil',    4,        auxil(1))
!
        auxil(2)=timedim

        r2dgrd(3)=timedim           ! Free surface

        u2dgrd(2)=r2dgrd(2)         ! 2D UBAR-type
        u2dgrd(3)=timedim

        v2dgrd(1)=r2dgrd(1)         ! 2D VBAR-type
        v2dgrd(3)=timedim

        p2dgrd(1)=u2dgrd(1)         !
        p2dgrd(2)=v2dgrd(2)         ! 2D vort-type
        p2dgrd(3)=timedim

# ifdef SOLVE3D

        r3dgrd(1)=r2dgrd(1)         !
        r3dgrd(2)=r2dgrd(2)         ! 3D RHO-type
        r3dgrd(4)=timedim           !

        u3dgrd(1)=u2dgrd(1)         !
        u3dgrd(2)=r2dgrd(2)         ! 3D U-type
        u3dgrd(3)=r3dgrd(3)         !
        u3dgrd(4)=timedim

        v3dgrd(1)=r2dgrd(1)         !
        v3dgrd(2)=v2dgrd(2)         ! 3D V-type
        v3dgrd(3)=r3dgrd(3)         !
        v3dgrd(4)=timedim

        w3dgrd(1)=r2dgrd(1)         !
        w3dgrd(2)=r2dgrd(2)         ! 3D W-type
        w3dgrd(4)=timedim           !

        p3dgrd(1)=u2dgrd(1)         !
        p3dgrd(2)=v2dgrd(2)         ! 3D vort-type
        p3dgrd(3)=r2dgrd(3)         !
        p3dgrd(4)=timedim           !

        pw3dgrd(1)=u2dgrd(1)         !
        pw3dgrd(2)=v2dgrd(2)         ! 3D vortW-type
        pw3dgrd(3)=w3dgrd(3)         !
        pw3dgrd(4)=timedim

# endif
!
!
! Define running parameters :
!--------------------------
!
! Define variables (time step number and time record indices)
! and their attributes
!
        ierr=nf_def_var (ncid, 'time_step', nf_int, 2, auxil,
     &                                                 vidTstep)
# ifdef NC4PAR
        ierr=nf_var_par_access(ncid,vidTstep,nf_collective)
# endif
        ierr=nf_put_att_text (ncid, vidTstep, 'long_name', 48,
     &       'time step and record numbers from initialization')
!
! Time.
!
        lvar=lenstr(vname(1,indxTime))
        ierr=nf_def_var (ncid, vname(1,indxTime)(1:lvar),
     &                            NF_DOUBLE, 1, timedim, vidTime)
# ifdef NC4PAR
        ierr=nf_var_par_access(ncid,vidTime,nf_collective)
# endif
!
# ifndef AVRH
        lvar=lenstr(vname(2,indxTime))
        ierr=nf_put_att_text (ncid, vidTime, 'long_name',
     &       lvar, vname(2,indxTime)(1:lvar))
# else
        text='avg'/ /vname(2,indxTime)
        lvar=lenstr(text)
        ierr=nf_put_att_text (ncid, vidTime, 'long_name',
     &       lvar, text(1:lvar))
# endif
!
        lvar=lenstr(vname(2,indxTime))
        ierr=nf_put_att_text (ncid, vidTime, 'long_name', lvar,
     &                                vname(2,indxTime)(1:lvar))
!
        lvar=lenstr(vname(3,indxTime))
        ierr=nf_put_att_text (ncid, vidTime, 'units',  lvar,
     &                                vname(3,indxTime)(1:lvar))
!
        lvar=lenstr(vname(4,indxTime))
        ierr=nf_put_att_text (ncid, vidTime, 'field',  lvar,
     &                                vname(4,indxTime)(1:lvar))

        call nf_add_attribute(ncid, vidTime, vname(:,indxTime), 5,
     &       NF_FOUT, ierr)

        vidOrigin=start_date_in_sec
!
! Diapycnal diagnostics variables.
! -------- ----------- --------



        do itrc=1,ntrc_diapycnal_trhs
          if (wrt(1)) then

!------------------------------
!
! indxdiapycnalTrhs
!
           lvar=lenstr(vname(1,indxdiapycnalTrhs+itrc-1))
           ierr=nf_def_var (ncid, vname(1,indxdiapycnalTrhs+itrc-1)(1:lvar),
     &                      NF_FOUT, 4, r3dgrd, viddiags_Trhs(itrc))
# ifdef NC4PAR
          ierr=nf_var_par_access(ncid,viddiags_Trhs(itrc),nf_collective)
# endif
# ifndef AVRH
           lvar=lenstr(vname(2,indxdiapycnalTrhs+itrc-1))
           ierr=nf_put_att_text (ncid, viddiags_Trhs(itrc), 'long_name',
     &                       lvar, vname(2,indxdiapycnalTrhs+itrc-1)(1:lvar))
# else
           text='averaged '/ /vname(2,indxdiapycnalTrhs+itrc-1)
           lvar=lenstr(text)
           ierr=nf_put_att_text (ncid, viddiags_Trhs(itrc), 'long_name',
     &                                            lvar, text(1:lvar))
# endif
           lvar=lenstr(vname(3,indxdiapycnalTrhs+itrc-1))
           ierr=nf_put_att_text (ncid, viddiags_Trhs(itrc), 'units',
     &                          lvar,vname(3,indxdiapycnalTrhs+itrc-1)(1:lvar))
           lvar=lenstr(vname(4,indxdiapycnalTrhs+itrc-1))
           ierr=nf_put_att_text (ncid,viddiags_Trhs(itrc), 'field',
     &                       lvar, vname(4,indxdiapycnalTrhs+itrc-1)(1:lvar))

       call nf_add_attribute(ncid,viddiags_Trhs(itrc)
     &                       ,vname(:,indxdiapycnalTrhs+itrc-1),5,NF_FOUT, ierr)
!
!------------------------------

        endif
      enddo


          if (wrt(1)) then


!------------------------------
!
! indxdiapycnalbflux
!
          lvar=lenstr(vname(1,indxdiapycnalbflux))
          ierr=nf_def_var (ncid, vname(1,indxdiapycnalbflux)(1:lvar),
     &                     NF_FOUT, 4, r3dgrd, viddiags_bflux)
#  ifdef NC4PAR
          ierr=nf_var_par_access(ncid,viddiags_bflux,nf_collective)
#  endif
#  ifdef AVRH
          text='averaged '/ /vname(2,indxdiapycnalbflux)
#  else
          text=vname(2,indxdiapycnalbflux)
#  endif
          lvar=lenstr(text)
          ierr=nf_put_att_text (ncid, viddiags_bflux, 'long_name',
     &                          lvar, text(1:lvar))
          lvar=lenstr(vname(3,indxdiapycnalbflux))
          ierr=nf_put_att_text (ncid, viddiags_bflux, 'units', lvar,
     &                          vname(3,indxdiapycnalbflux)(1:lvar))
          lvar=lenstr(vname(4,indxdiapycnalbflux))
          ierr=nf_put_att_text (ncid, viddiags_bflux, 'field',
     &                          lvar, vname(4,indxdiapycnalbflux)(1:lvar))
          call nf_add_attribute(ncid, viddiags_bflux,
     &                          vname(:,indxdiapycnalbflux), 5,
     &                          NF_FOUT, ierr)

!------------------------------
!
! indxdiapycnaldiffusivity
!
          lvar=lenstr(vname(1,indxdiapycnaldiffusivity))
          ierr=nf_def_var (ncid, vname(1,indxdiapycnaldiffusivity)(1:lvar),
     &                     NF_FOUT, 4, r3dgrd, viddiags_diff)
#  ifdef NC4PAR
          ierr=nf_var_par_access(ncid,viddiags_diff,nf_collective)
#  endif
#  ifdef AVRH
          text='averaged '/ /vname(2,indxdiapycnaldiffusivity)
#  else
          text=vname(2,indxdiapycnaldiffusivity)
#  endif
          lvar=lenstr(text)
          ierr=nf_put_att_text (ncid, viddiags_diff, 'long_name',
     &                          lvar, text(1:lvar))
          lvar=lenstr(vname(3,indxdiapycnaldiffusivity))
          ierr=nf_put_att_text (ncid, viddiags_diff, 'units', lvar,
     &                          vname(3,indxdiapycnaldiffusivity)(1:lvar))
          lvar=lenstr(vname(4,indxdiapycnaldiffusivity))
          ierr=nf_put_att_text (ncid, viddiags_diff, 'field',
     &                          lvar, vname(4,indxdiapycnaldiffusivity)(1:lvar))
          call nf_add_attribute(ncid, viddiags_diff,
     &                          vname(:,indxdiapycnaldiffusivity), 5,
     &                          NF_FOUT, ierr)

!------------------------------
!
! indxdiapycnalgradb2
!
          lvar=lenstr(vname(1,indxdiapycnalgradb2))
          ierr=nf_def_var (ncid, vname(1,indxdiapycnalgradb2)(1:lvar),
     &                     NF_FOUT, 4, r3dgrd, viddiags_gradb2)
#  ifdef NC4PAR
          ierr=nf_var_par_access(ncid,viddiags_gradb2,nf_collective)
#  endif
#  ifdef AVRH
          text='averaged '/ /vname(2,indxdiapycnalgradb2)
#  else
          text=vname(2,indxdiapycnalgradb2)
#  endif
          lvar=lenstr(text)
          ierr=nf_put_att_text (ncid, viddiags_gradb2, 'long_name',
     &                          lvar, text(1:lvar))
          lvar=lenstr(vname(3,indxdiapycnalgradb2))
          ierr=nf_put_att_text (ncid, viddiags_gradb2, 'units', lvar,
     &                          vname(3,indxdiapycnalgradb2)(1:lvar))
          lvar=lenstr(vname(4,indxdiapycnalgradb2))
          ierr=nf_put_att_text (ncid, viddiags_gradb2, 'field',
     &                          lvar, vname(4,indxdiapycnalgradb2)(1:lvar))
          call nf_add_attribute(ncid, viddiags_gradb2,
     &                          vname(:,indxdiapycnalgradb2), 5,
     &                          NF_FOUT, ierr)


        endif

!
! Leave definition mode.
! ----- ---------- -----
!
        ierr=nf_enddef(ncid)
        MPI_master_only write(stdout,'(6x,4A,1x,A,i4)')
# ifdef AVRH
     &        'DEF_DIAGS_DIAPYCNAL_AVG - Created ',
# else
     &        'DEF_DIAGS_DIAPYCNAL - Created ',
# endif /*AVRH*/
     &                'new netCDF file ''',
     &                 ncname(1:lstr), '''.'
     &                 MYID
!
! Open an existing file and prepare for appending data.
! ==== == ======== ==== === ======= === ========= =====
! Inquire about the dimensions and variables. Check for
! consistency with model dimensions. In the case when file
! is rejected (whether it cannot be opened, or something
! is wrong with its dimensions) create a new file.2
!
! After that verify that all necessary variables are already
! defined there and find their netCDF IDs.
!
      elseif (ncid.eq.-1) then
# ifndef NC4PAR
        ierr=nf_open (ncname(1:lstr), nf_write, ncid)
# else
        MPI_master_only write(stdout,*) "Open file in parallel"
        ierr=nf_open_par (ncname(1:lstr), IOR(nf_write, nf_mpiio),
     &     MPI_COMM_WORLD, MPI_INFO_NULL, ncid)
# endif
        if (ierr.eq. nf_noerr) then
          ierr=checkdims (ncid, ncname, lstr, rec)
          if (ierr .eq. nf_noerr) then
            if (rec_per_file.eq.0) then
              ierr=rec+1 - total_rec
            else
              ierr=rec+1 - (1+mod(total_rec-1, rec_per_file))
            endif
            if (ierr.gt.0) then
              MPI_master_only write( stdout,
     &                 '(/1x,A,I5,1x,A/8x,3A,I5,/8x,A,I5,1x,A/)'
     &           ) 'WARNING: def_diags_diapycnal: Actual number of records',
     &               rec,  'in netCDF file',  '''',  ncname(1:lstr),
     &             ''' exceeds the record number from restart data',
     &             rec+1-ierr,'/', total_rec,', restart is assumed.'
              rec=rec-ierr
            elseif (rec_per_file.eq.0) then
              total_rec=rec+1           ! <-- set to the next record
# if defined MPI & !defined PARALLEL_FILES & !defined NC4PAR
              if (mynode.gt.0) total_rec=total_rec-1
# endif
            endif
            ierr=nf_noerr
          endif
        endif
!
        if (ierr. ne. nf_noerr) then
# if defined MPI & !defined PARALLEL_FILES  & !defined NC4PAR
          if (mynode.eq.0) then
            create_new_file=.true.
            goto 10
          else
        write(stdout,'(/1x,4A,2x,A,I4/)') 'def_his/avg ERROR: ',
     &         'Cannot open file ''', ncname(1:lstr), '''.'
     &                   MYID
            goto 99                                       !--> ERROR
          endif
# else
          create_new_file=.true.
          goto 10
# endif
        endif
!
! Find netCDF IDs of evolving model variables:
! ---- ------ --- -- -------- ----- ----------
!
! Time step indices:
!
        ierr=nf_inq_varid (ncid, 'time_step', vidTstep)
        if (ierr .ne. nf_noerr) then
          write(stdout,1) 'time_step', ncname(1:lstr)
          goto 99                                         !--> ERROR
        endif
# ifdef NC4PAR
        ierr=nf_var_par_access(ncid,vidTstep,nf_collective)
# endif
!
! Time.
!
        lvar=lenstr(vname(1,indxTime))
        ierr=nf_inq_varid (ncid,vname(1,indxTime)(1:lvar),vidTime)
        if (ierr .ne. nf_noerr) then
          write(stdout,1) vname(1,indxTime)(1:lvar), ncname(1:lstr)
          goto 99                                         !--> ERROR
        endif
# ifdef NC4PAR
        ierr=nf_var_par_access(ncid,vidTime,nf_collective)
# endif

        call tool_check_output_origin(ncid, vidTime, start_date_in_sec,
     &                                 vidOrigin)
!
! diapycnal diagnostics variables :
! --------- ----------- ----------

      if (wrt(1)) then



!
! indxdiapycnalbflux
!
         lvar=lenstr(vname(1,indxdiapycnalbflux))
         ierr=nf_inq_varid (ncid, vname(1,indxdiapycnalbflux)(1:lvar),
     &                      viddiags_bflux)
         if (ierr .ne. nf_noerr) then
           write(stdout,1) vname(1,indxdiapycnalbflux)(1:lvar),
     &                     ncname(1:lstr)
           goto 99                                       !--> ERROR
         endif
#  ifdef NC4PAR
         ierr=nf_var_par_access(ncid,viddiags_bflux,nf_collective)
#  endif
!
! indxdiapycnaldiffusivity
!
         lvar=lenstr(vname(1,indxdiapycnaldiffusivity))
         ierr=nf_inq_varid (ncid, vname(1,indxdiapycnaldiffusivity)(1:lvar),
     &                      viddiags_diff)
         if (ierr .ne. nf_noerr) then
           write(stdout,1) vname(1,indxdiapycnaldiffusivity)(1:lvar),
     &                     ncname(1:lstr)
           goto 99                                       !--> ERROR
         endif
#  ifdef NC4PAR
         ierr=nf_var_par_access(ncid,viddiags_diff,nf_collective)
#  endif
!
! indxdiapycnalgradb2
!
         lvar=lenstr(vname(1,indxdiapycnalgradb2))
         ierr=nf_inq_varid (ncid, vname(1,indxdiapycnalgradb2)(1:lvar),
     &                      viddiags_gradb2)
         if (ierr .ne. nf_noerr) then
           write(stdout,1) vname(1,indxdiapycnalgradb2)(1:lvar),
     &                     ncname(1:lstr)
           goto 99                                       !--> ERROR
         endif
#  ifdef NC4PAR
         ierr=nf_var_par_access(ncid,viddiags_gradb2,nf_collective)
#  endif
      endif

! ---------------------------------

      do itrc=1,ntrc_diapycnal_trhs
        if (wrt(1)) then
!
!
! indxdiapycnalTrhs
!
          lvar=lenstr(vname(1,indxdiapycnalTrhs+itrc-1))
          ierr=nf_inq_varid (ncid, vname(1,indxdiapycnalTrhs+itrc-1)(1:lvar),
     &                                            viddiags_Trhs(itrc))
          if (ierr .ne. nf_noerr) then
            write(stdout,1) vname(1,indxdiapycnalTrhs+itrc-1)(1:lvar),
     &                                         ncname(1:lstr)
            goto 99                                       !--> ERROR
          endif
# ifdef NC4PAR
          ierr=nf_var_par_access(ncid,viddiags_Trhs(itrc),nf_collective)
# endif
!
        endif
      enddo

! ---------------------------------

!
        MPI_master_only write(*,'(6x,2A,i4,1x,A,i4)')
     &                     'DEF_DIAGS_DIAPYCNAL -- Opened ',
     &                     'existing file  from record =', rec
     &                      MYID
!
# if defined MPI & !defined PARALLEL_FILES  & !defined NC4PAR
      else
        ierr=nf_open (ncname(1:lstr), nf_write, ncid)
        if (ierr .ne. nf_noerr) then
          MPI_master_only write(stdout,'(/1x,4A,2x,A,I4/)')
     &                'def_diags_diapycnal: ERROR: ',
     &                'Cannot open file ''', ncname(1:lstr), '''.'
     &                 MYID
          goto 99                                         !--> ERROR
        endif
# endif
!
      endif             !<--  create_new_file
!
      ierr=nf_set_fill (ncid, nf_nofill, lvar)
      if (ierr .ne. nf_noerr) then
        MPI_master_only write(*,'(6x,2A,i4,1x,A,i4)')
     &    'def_diags_diapycnal ERROR: Cannot ',
     &    'switch to ''nf_nofill'' more; netCDF error code =', ierr
      endif
   1  format(/1x,'def_diags_diapycnal ERROR: Cannot find variable ''',
     &                   A, ''' in netCDF file ''', A, '''.'/)

!
  11  format(/' def_diags_diapycnal - unable to create diag file: ',a)
  20  format(/' def_diags_diapycnal - error while writing variable: ',a,
     &        /,15x,'into diag  file: ',a)
!
  99  return
      end
!
# undef ncname
# undef rec_per_file
# undef wrt
# undef vidTime
# undef vidOrigin
# undef vidTstep
!

#  undef viddiags_bflux
#  undef viddiags_diff
#  undef viddiags_gradb2
# undef viddiags_Trhs
!
# ifdef AVERAGES
#  ifndef AVRH
#   define AVRH
#   include "def_diags_diapycnal.F"
#  endif
# endif /* AVERAGES */
!
#else /*DIAGNOSTICS_DIAPYCNAL */
      subroutine def_diags_diapycnal_empty()
      return
      end
#endif /* DIAGNOSTICS_DIAPYCNAL */

